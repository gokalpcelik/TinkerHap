//! Merging nearby phased variants into MNP and complex records.
//!
//! This only reads the phasing results; nothing here feeds back into them.

use crate::mnv_reads::{ClipRange, Observations};
use crate::vcfio::{Edit, PhaseSet, Variant};
use anyhow::{bail, Result};

/// Longest repeat the counting anchors are moved past.
const MAX_REPEAT: i64 = 200;
/// Longest repeat unit recognised around complex indels.
const MAX_PERIOD: i64 = 6;

#[derive(Debug, Clone, Copy)]
pub struct Params {
    /// Largest distance between changed bases (1 = adjacent).
    pub distance: i64,
    pub max_length: usize,
    pub min_reads: u32,
    pub min_fraction: f64,
    pub min_bq: u8,
}

/// A change to the reference: replace `[start, end)` (0-based) with `alt`.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Change {
    start: i64,
    end: i64,
    alt: Vec<u8>,
}

impl Change {
    /// Strip the shared prefix, then the shared suffix.
    fn new(pos0: i64, reference: &[u8], alt: &[u8]) -> Option<Change> {
        let prefix = reference
            .iter()
            .zip(alt)
            .take_while(|(a, b)| a == b)
            .count();
        let (r, a) = (&reference[prefix..], &alt[prefix..]);
        let suffix = r
            .iter()
            .rev()
            .zip(a.iter().rev())
            .take_while(|(x, y)| x == y)
            .count();
        let (r, a) = (&r[..r.len() - suffix], &a[..a.len() - suffix]);
        if r.is_empty() && a.is_empty() {
            return None;
        }
        let start = pos0 + prefix as i64;
        Some(Change {
            start,
            end: start + r.len() as i64,
            alt: a.to_vec(),
        })
    }

    fn is_indel(&self) -> bool {
        self.alt.len() as i64 != self.end - self.start
    }
}

/// A reference interval `[lo, hi)`; empty for a pure insertion point.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Span {
    lo: i64,
    hi: i64,
}

impl Span {
    /// Whether a change belongs to this span. Insertions at either edge do.
    fn touches(&self, lo: i64, hi: i64) -> bool {
        if lo == hi {
            self.lo <= lo && lo <= self.hi
        } else if self.lo == self.hi {
            lo <= self.lo && self.lo <= hi
        } else {
            lo < self.hi && self.lo < hi
        }
    }

    fn cover(&mut self, lo: i64, hi: i64) -> bool {
        let before = *self;
        self.lo = self.lo.min(lo);
        self.hi = self.hi.max(hi);
        before != *self
    }

    /// Distance to another interval, 1 meaning adjacent, <= 0 overlapping.
    fn distance(&self, lo: i64, hi: i64) -> i64 {
        (lo - self.hi).max(self.lo - hi) + 1
    }
}

/// A `PASS` variant carrying at least one ALT.
#[derive(Debug)]
struct Candidate {
    /// Index of the variant in the region.
    index: usize,
    /// Changed bases over both genotype alleles.
    lo: i64,
    hi: i64,
    /// The same, widened past repeats for indels.
    ext_lo: i64,
    ext_hi: i64,
    /// Diploid, fully called, plain bases: can take part in a merge.
    plain: bool,
}

/// A group of candidates close enough that they might be merged.
#[derive(Debug)]
struct Window {
    members: Vec<Candidate>,
    /// Reference bases starting at `ref_start`.
    ref_start: i64,
    reference: Vec<u8>,
}

impl Window {
    /// Reference bases of `[lo, hi)`.
    fn bases(&self, lo: i64, hi: i64) -> &[u8] {
        &self.reference[(lo - self.ref_start) as usize..(hi - self.ref_start) as usize]
    }
}

/// The candidate windows of a region.
#[derive(Debug, Default)]
pub struct Plan {
    windows: Vec<Window>,
    /// Alignment ranges to collect, one per window.
    pub clips: Vec<ClipRange>,
}

fn plain_bases(s: &[u8]) -> bool {
    !s.is_empty()
        && s.iter()
            .all(|b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T' | b'N'))
}

/// Allele index of a raw genotype value.
fn allele_of(g: i32, n_alleles: usize) -> Option<usize> {
    usize::try_from((g >> 1) - 1)
        .ok()
        .filter(|&a| a < n_alleles)
}

/// The change allele `a` of a variant makes, if any.
fn change_of(v: &Variant, a: usize) -> Option<Change> {
    if a == 0 {
        return None;
    }
    Change::new(
        v.pos - 1,
        &v.alleles[0].to_ascii_uppercase(),
        &v.alleles[a].to_ascii_uppercase(),
    )
}

fn candidate(index: usize, v: &Variant) -> Option<Candidate> {
    if !v.merge.as_ref()?.pass {
        return None;
    }
    let genotype = &v.sample.as_ref()?.genotype;
    let carried: Vec<usize> = genotype
        .iter()
        .filter_map(|&g| allele_of(g, v.alleles.len()))
        .filter(|&a| a > 0)
        .collect();
    if carried.is_empty() {
        return None;
    }
    let plain = genotype.len() == 2
        && genotype
            .iter()
            .all(|&g| allele_of(g, v.alleles.len()).is_some())
        && plain_bases(&v.alleles[0])
        && carried.iter().all(|&a| plain_bases(&v.alleles[a]));
    let (lo, hi) = if plain {
        let changes: Vec<Change> = carried.iter().filter_map(|&a| change_of(v, a)).collect();
        (
            changes.iter().map(|c| c.start).min()?,
            changes.iter().map(|c| c.end).max()?,
        )
    } else {
        (v.pos - 1, v.pos - 1 + v.alleles[0].len() as i64)
    };
    Some(Candidate {
        index,
        lo,
        hi,
        ext_lo: lo,
        ext_hi: hi,
        plain,
    })
}

/// How far an indel could be shifted by an aligner: `(leftmost, rightmost)`.
fn repeat_extent(change: &Change, at: impl Fn(i64) -> Option<u8>) -> (i64, i64) {
    let (start, end) = (change.start, change.end);
    let (mut left, mut right) = (start, end);
    // Positions `a` and `b` hold the same reference base.
    let same = |a: i64, b: i64| at(a).is_some() && at(a) == at(b);

    // Short tandem repeats around the change.
    for period in 1..=MAX_PERIOD {
        let mut r = end;
        while r - end < MAX_REPEAT && same(r, r - period) {
            r += 1;
        }
        let mut l = start;
        while start - l < MAX_REPEAT && same(l - 1, l - 1 + period) {
            l -= 1;
        }
        left = left.min(l);
        right = right.max(r);
    }

    // Exact shifting of a pure deletion or insertion of any length.
    if change.alt.is_empty() {
        let len = end - start;
        let mut j = 0;
        while j < MAX_REPEAT && same(end + j, start + j) {
            j += 1;
        }
        right = right.max(end + j);
        let mut j = 0;
        while j < MAX_REPEAT && same(start - 1 - j, start - 1 - j + len) {
            j += 1;
        }
        left = left.min(start - j);
    } else if start == end {
        let ins = &change.alt;
        let n = ins.len() as i64;
        let mut j = 0;
        while j < MAX_REPEAT && at(start + j) == Some(ins[(j % n) as usize]) {
            j += 1;
        }
        right = right.max(start + j);
        let mut j = 0;
        while j < MAX_REPEAT && at(start - 1 - j) == Some(ins[(n - 1 - j % n) as usize]) {
            j += 1;
        }
        left = left.min(start - j);
    }
    (left, right)
}

impl Plan {
    /// Find the candidate windows. `fetch(start, end)` returns the reference
    /// bases of `[start, end)`, possibly fewer at the end of the contig.
    pub fn build(
        variants: &[Variant],
        params: &Params,
        mut fetch: impl FnMut(i64, i64) -> Result<Vec<u8>>,
    ) -> Result<Plan> {
        let mut candidates: Vec<Candidate> = variants
            .iter()
            .enumerate()
            .filter_map(|(i, v)| candidate(i, v))
            .collect();
        candidates.sort_by_key(|c| (c.lo, c.index));

        let mut groups: Vec<Vec<Candidate>> = Vec::new();
        let mut reach = 0;
        for c in candidates {
            match groups.last_mut() {
                Some(g) if c.lo - reach < params.distance => {
                    reach = reach.max(c.hi);
                    g.push(c);
                }
                _ => {
                    reach = c.hi;
                    groups.push(vec![c]);
                }
            }
        }

        let mut plan = Plan::default();
        for mut members in groups.into_iter().filter(|g| g.len() > 1) {
            let lo = members.iter().map(|c| c.lo).min().unwrap_or(0);
            let hi = members.iter().map(|c| c.hi).max().unwrap_or(0);
            // Records may start before the changed bases (REF anchors).
            let first_pos = members
                .iter()
                .map(|c| variants[c.index].pos - 1)
                .min()
                .unwrap_or(lo);
            let last_end = members
                .iter()
                .map(|c| {
                    let v = &variants[c.index];
                    v.pos - 1 + v.alleles[0].len() as i64
                })
                .max()
                .unwrap_or(hi);
            let margin = MAX_REPEAT + 2 * MAX_PERIOD;
            let ref_start = (first_pos.min(lo) - margin).max(0);
            let mut reference = fetch(ref_start, last_end.max(hi) + margin)?;
            reference.make_ascii_uppercase();
            let window = Window {
                members: Vec::new(),
                ref_start,
                reference,
            };
            let at = |p: i64| {
                usize::try_from(p - window.ref_start)
                    .ok()
                    .and_then(|i| window.reference.get(i).copied())
            };

            for c in &mut members {
                let v = &variants[c.index];
                let start = v.pos - 1;
                let matches = v.alleles[0]
                    .iter()
                    .enumerate()
                    .all(|(i, b)| at(start + i as i64) == Some(b.to_ascii_uppercase()));
                if !matches {
                    bail!(
                        "REF of the variant at position {} does not match the reference \
                         FASTA (wrong --reference?)",
                        v.pos
                    );
                }
                if !c.plain {
                    continue;
                }
                let genotype = &v
                    .sample
                    .as_ref()
                    .expect("candidates have a sample")
                    .genotype;
                for &g in genotype {
                    let change = allele_of(g, v.alleles.len()).and_then(|a| change_of(v, a));
                    if let Some(change) = change.filter(Change::is_indel) {
                        let (l, r) = repeat_extent(&change, at);
                        c.ext_lo = c.ext_lo.min(l);
                        c.ext_hi = c.ext_hi.max(r);
                    }
                }
            }
            let first = members.iter().map(|c| c.ext_lo).min().unwrap_or(lo) - 1;
            let last = members.iter().map(|c| c.ext_hi).max().unwrap_or(hi);
            plan.clips.push(ClipRange { first, last });
            plan.windows.push(Window { members, ..window });
        }
        // Repeat widening can reach into neighbouring windows: keep both clip
        // bounds ascending, as the read collector requires.
        for i in 1..plan.clips.len() {
            plan.clips[i].last = plan.clips[i].last.max(plan.clips[i - 1].last);
        }
        for i in (1..plan.clips.len()).rev() {
            plan.clips[i - 1].first = plan.clips[i - 1].first.min(plan.clips[i].first);
        }
        Ok(plan)
    }
}

/// Why a proposed record was not written.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Reject {
    /// Two variants overlap on one haplotype.
    Conflict,
    /// A nearby variant is unphased, in another phase set, or duplicated.
    Neighbour,
    /// The record would cross the boundary of the phased region.
    Boundary,
    TooLong,
    /// The reads do not confirm the combined alleles.
    Support,
}

#[derive(Debug, Clone, Default)]
pub struct Stats {
    pub written: u64,
    pub conflict: u64,
    pub neighbour: u64,
    pub boundary: u64,
    pub too_long: u64,
    pub support: u64,
}

impl Stats {
    fn reject(&mut self, why: Reject) {
        match why {
            Reject::Conflict => self.conflict += 1,
            Reject::Neighbour => self.neighbour += 1,
            Reject::Boundary => self.boundary += 1,
            Reject::TooLong => self.too_long += 1,
            Reject::Support => self.support += 1,
        }
    }

    pub fn add(&mut self, o: &Stats) {
        self.written += o.written;
        self.conflict += o.conflict;
        self.neighbour += o.neighbour;
        self.boundary += o.boundary;
        self.too_long += o.too_long;
        self.support += o.support;
    }

    pub fn summary(&self) -> [String; 2] {
        [
            format!("MNV: {} merged records written", self.written),
            format!(
                "MNV: rejected {} unconfirmed by reads, {} overlapping on one haplotype, \
                 {} next to unusable variants, {} too long, {} at region boundaries",
                self.support, self.conflict, self.neighbour, self.too_long, self.boundary
            ),
        ]
    }
}

/// One merged record, before the haplotype offset is applied.
#[derive(Debug, Clone)]
pub struct Merged {
    /// 1-based position.
    pub pos: i64,
    /// REF followed by one or two ALTs.
    pub alleles: Vec<Vec<u8>>,
    pub genotype: [usize; 2],
    /// Local haplotype number; `None` when all components are homozygous.
    pub phase_set: Option<u32>,
    pub qual: Option<f32>,
    pub gq: Option<i32>,
    pub depth: u32,
    pub allele_depth: Vec<u32>,
    pub components: Vec<String>,
}

impl Merged {
    pub fn kind(&self) -> &'static str {
        let reference = &self.alleles[0];
        let alts = &self.alleles[1..];
        if alts.iter().all(|a| a.len() == reference.len()) {
            if reference.len() == 1 {
                "SNV"
            } else {
                "MNV"
            }
        } else if alts.iter().all(|a| {
            a.len() != reference.len() && a.len().min(reference.len()) == 1 && a[0] == reference[0]
        }) {
            "INDEL"
        } else {
            "COMPLEX"
        }
    }

    /// The VCF data line.
    pub fn line(&self, contig: &str, offset: u32) -> String {
        let text = |a: &[u8]| String::from_utf8_lossy(a).into_owned();
        let alts: Vec<String> = self.alleles[1..].iter().map(|a| text(a)).collect();
        let opt = |v: Option<String>| v.unwrap_or_else(|| ".".into());
        let separator = if self.phase_set.is_some() { '|' } else { '/' };
        let join = |v: &[u32]| v.iter().map(u32::to_string).collect::<Vec<_>>().join(",");
        let vaf: Vec<String> = self.allele_depth[1..]
            .iter()
            .map(|&a| format!("{:.6}", f64::from(a) / f64::from(self.depth.max(1))))
            .collect();
        format!(
            "{contig}\t{}\t.\t{}\t{}\t{}\tPASS\tTYPE={};COMPONENTS={}\t\
             GT:GQ:PS:DP:AD:VAF\t{}{separator}{}:{}:{}:{}:{}:{}",
            self.pos,
            text(&self.alleles[0]),
            alts.join(","),
            opt(self.qual.map(|q| q.to_string())),
            self.kind(),
            self.components.join(","),
            self.genotype[0],
            self.genotype[1],
            opt(self.gq.map(|v| v.to_string())),
            opt(self.phase_set.map(|p| (p + offset).to_string())),
            self.depth,
            join(&self.allele_depth),
            vaf.join(","),
        )
    }
}

/// A candidate with its phasing outcome.
struct Placed<'a> {
    candidate: &'a Candidate,
    /// `None` when the variant cannot be merged.
    haplotypes: Option<Haplotypes>,
}

struct Haplotypes {
    changes: [Option<Change>; 2],
    /// Phase set of a heterozygous call; `None` for homozygous.
    phase_set: Option<u32>,
    /// Genotype as it appears in the phased output.
    genotype: [usize; 2],
}

/// Where a variant sits on the haplotypes, according to the phasing output.
fn haplotypes(v: &Variant, edit: Option<&Edit>) -> Option<Haplotypes> {
    let edit = edit?;
    let [g0, g1] = edit.genotype[..] else {
        return None;
    };
    let a = allele_of(g0, v.alleles.len())?;
    let b = allele_of(g1, v.alleles.len())?;
    let homozygous = v.alleles[a] == v.alleles[b];
    let phase_set = if homozygous {
        None
    } else {
        // Only a phase assigned in this run counts.
        match edit.ps {
            PhaseSet::Local(n) if !edit.reverted && g1 & 1 != 0 => Some(n),
            _ => return None,
        }
    };
    Some(Haplotypes {
        changes: [change_of(v, a), change_of(v, b)],
        phase_set,
        genotype: [a, b],
    })
}

/// Chains of at least two changes on one haplotype within `distance`.
fn chains(placed: &[Placed<'_>], haplotype: usize, distance: i64, out: &mut Vec<Span>) {
    let mut changes: Vec<&Change> = placed
        .iter()
        .filter_map(|p| p.haplotypes.as_ref()?.changes[haplotype].as_ref())
        .collect();
    changes.sort_by_key(|c| (c.start, c.end));
    let mut current: Option<(Span, usize)> = None;
    for c in changes {
        match &mut current {
            Some((span, n)) if c.start - span.hi < distance => {
                span.cover(c.start, c.end);
                *n += 1;
            }
            _ => {
                if let Some((span, 2..)) = current {
                    out.push(span);
                }
                current = Some((
                    Span {
                        lo: c.start,
                        hi: c.end,
                    },
                    1,
                ));
            }
        }
    }
    if let Some((span, 2..)) = current {
        out.push(span);
    }
}

/// Whether a variant belongs to both spans: an insertion on the edge between
/// two spans does, although the spans themselves only meet there.
fn share_a_variant(placed: &[Placed<'_>], a: Span, b: Span) -> bool {
    placed
        .iter()
        .filter_map(|p| p.haplotypes.as_ref())
        .any(|h| {
            let in_span = |s: Span| {
                h.changes
                    .iter()
                    .flatten()
                    .any(|c| s.touches(c.start, c.end))
            };
            in_span(a) && in_span(b)
        })
}

/// Grow spans over every variant they touch and join spans that meet. A touched
/// variant is covered with both of its alleles, which may change different bases.
fn settle(placed: &[Placed<'_>], spans: &mut Vec<Span>) {
    loop {
        let mut changed = false;
        for span in spans.iter_mut() {
            for h in placed.iter().filter_map(|p| p.haplotypes.as_ref()) {
                let changes = || h.changes.iter().flatten();
                if changes().any(|c| span.touches(c.start, c.end)) {
                    for c in changes() {
                        changed |= span.cover(c.start, c.end);
                    }
                }
            }
        }
        spans.sort_by_key(|s| (s.lo, s.hi));
        let mut joined: Vec<Span> = Vec::with_capacity(spans.len());
        for s in spans.drain(..) {
            match joined.last_mut() {
                Some(last)
                    if last.touches(s.lo, s.hi)
                        || s.touches(last.lo, last.hi)
                        || share_a_variant(placed, *last, s) =>
                {
                    last.cover(s.lo, s.hi);
                    changed = true;
                }
                _ => joined.push(s),
            }
        }
        *spans = joined;
        if !changed {
            break;
        }
    }
}

/// The reference over `span` with the changes applied; `None` if they overlap.
fn apply(window: &Window, span: Span, mut changes: Vec<&Change>) -> Option<Vec<u8>> {
    changes.sort_by_key(|c| (c.start, c.end));
    let mut out = Vec::new();
    let mut at = span.lo;
    let mut previous: Option<&Change> = None;
    for c in changes {
        if let Some(p) = previous {
            let twin_insertions = p.start == p.end && c.start == c.end && p.start == c.start;
            if c.start < p.end || twin_insertions {
                return None;
            }
        }
        out.extend_from_slice(window.bases(at, c.start));
        out.extend_from_slice(&c.alt);
        at = c.end;
        previous = Some(c);
    }
    out.extend_from_slice(window.bases(at, span.hi));
    Some(out)
}

/// Make alleles VCF-compliant: none empty, shared ends stripped.
fn normalise(window: &Window, mut start: i64, alleles: &mut [Vec<u8>]) -> i64 {
    if alleles.iter().any(Vec::is_empty) && start > window.ref_start {
        start -= 1;
        let anchor = window.bases(start, start + 1)[0];
        for a in alleles.iter_mut() {
            a.insert(0, anchor);
        }
    }
    while alleles.iter().all(|a| a.len() > 1)
        && alleles.windows(2).all(|w| w[0].last() == w[1].last())
    {
        for a in alleles.iter_mut() {
            a.pop();
        }
    }
    while alleles.iter().all(|a| a.len() > 1) && alleles.windows(2).all(|w| w[0][0] == w[1][0]) {
        for a in alleles.iter_mut() {
            a.remove(0);
        }
        start += 1;
    }
    start
}

/// Everything about the region the evaluation needs.
pub struct Input<'a> {
    pub variants: &'a [Variant],
    pub edits: &'a [Option<Edit>],
    pub reads: &'a Observations,
    /// The phased region, `[start, end)`.
    pub start: i64,
    pub end: i64,
}

/// Try to build the record of one span. `Ok(None)`: nothing differs from the
/// reference.
fn build_record(
    window: &Window,
    placed: &[Placed<'_>],
    span: Span,
    input: &Input<'_>,
    members: &[u32],
    params: &Params,
) -> Result<Option<Merged>, Reject> {
    if (input.start > 0 && span.lo - params.distance < input.start) || span.hi > input.end {
        return Err(Reject::Boundary);
    }

    let inside = |p: &Placed<'_>| {
        p.haplotypes.as_ref().is_some_and(|h| {
            h.changes
                .iter()
                .flatten()
                .any(|c| span.touches(c.start, c.end))
        })
    };
    let components: Vec<&Placed<'_>> = placed.iter().filter(|p| inside(p)).collect();

    let mut phase_set = None;
    for h in components.iter().filter_map(|p| p.haplotypes.as_ref()) {
        if let Some(ps) = h.phase_set {
            if phase_set.is_some_and(|other| other != ps) {
                return Err(Reject::Neighbour);
            }
            phase_set = Some(ps);
        }
    }
    for p in placed {
        if span.distance(p.candidate.lo, p.candidate.hi) > params.distance {
            continue;
        }
        let usable = match &p.haplotypes {
            None => false,
            Some(h) => h.phase_set.is_none() || h.phase_set == phase_set,
        };
        if !usable {
            return Err(Reject::Neighbour);
        }
    }

    let mut sequences = Vec::with_capacity(2);
    for haplotype in 0..2 {
        let changes = components
            .iter()
            .filter_map(|p| p.haplotypes.as_ref()?.changes[haplotype].as_ref())
            .collect();
        sequences.push(apply(window, span, changes).ok_or(Reject::Conflict)?);
    }

    let reference = window.bases(span.lo, span.hi).to_vec();
    let mut alleles = vec![reference];
    let mut genotype = [0; 2];
    for (haplotype, sequence) in sequences.into_iter().enumerate() {
        genotype[haplotype] = match alleles.iter().position(|a| *a == sequence) {
            Some(i) => i,
            None => {
                alleles.push(sequence);
                alleles.len() - 1
            }
        };
    }
    if alleles.len() == 1 {
        return Ok(None);
    }

    // Anchors for counting: the nearest bases outside the (widened) changes.
    let left = components
        .iter()
        .map(|p| p.candidate.ext_lo)
        .fold(span.lo, i64::min)
        - 1;
    let right = components
        .iter()
        .map(|p| p.candidate.ext_hi)
        .fold(span.hi, i64::max);
    let end_of_reference = window.ref_start + window.reference.len() as i64;
    if left < window.ref_start || right >= end_of_reference {
        return Err(Reject::Boundary);
    }
    let between: Vec<Vec<u8>> = alleles
        .iter()
        .map(|a| {
            [
                window.bases(left + 1, span.lo),
                a,
                window.bases(span.hi, right),
            ]
            .concat()
        })
        .collect();

    let mut shown = alleles;
    let start = normalise(window, span.lo, &mut shown);
    if shown.iter().any(|a| a.len() > params.max_length) {
        return Err(Reject::TooLong);
    }

    let counts = input
        .reads
        .count(members, left, right, &between, params.min_bq);
    let alt_depth: u32 = counts.alleles[1..].iter().sum();
    // Fragments showing the reference only count against a call without it.
    let denominator = if genotype.contains(&0) {
        counts.depth - counts.alleles[0]
    } else {
        counts.depth
    };
    if counts.alleles[1..].iter().any(|&a| a < params.min_reads)
        || denominator == 0
        || f64::from(alt_depth) / f64::from(denominator) < params.min_fraction
    {
        return Err(Reject::Support);
    }

    let mut ordered = components;
    ordered.sort_by_key(|p| p.candidate.index);
    let variants: Vec<(&Variant, &Haplotypes)> = ordered
        .iter()
        .map(|p| {
            (
                &input.variants[p.candidate.index],
                p.haplotypes.as_ref().expect("components are usable"),
            )
        })
        .collect();
    let describe = |&(v, h): &(&Variant, &Haplotypes)| {
        let text = |a: usize| String::from_utf8_lossy(&v.alleles[a]).into_owned();
        let mut carried: Vec<usize> = h.genotype.iter().copied().filter(|&a| a > 0).collect();
        carried.dedup();
        let alts: Vec<String> = carried.iter().map(|&a| text(a)).collect();
        let separator = if h.phase_set.is_some() { '|' } else { '/' };
        format!(
            "{}:{}:{}:{}{separator}{}",
            v.pos,
            text(0),
            alts.join("/"),
            h.genotype[0],
            h.genotype[1]
        )
    };
    let info = |v: &Variant| v.merge.clone().unwrap_or_default();

    Ok(Some(Merged {
        pos: start + 1,
        alleles: shown,
        genotype,
        phase_set,
        qual: variants
            .iter()
            .filter_map(|(v, _)| info(v).qual)
            .reduce(f32::min),
        gq: variants.iter().filter_map(|(v, _)| info(v).gq).min(),
        depth: counts.depth,
        allele_depth: counts.alleles,
        components: variants.iter().map(describe).collect(),
    }))
}

/// Build the merged records of a region, sorted by position.
pub fn merge(plan: &Plan, input: &Input<'_>, params: &Params) -> (Vec<Merged>, Stats) {
    let mut out = Vec::new();
    let mut stats = Stats::default();
    let reads = input.reads.by_window(plan.windows.len());
    for (window, members) in plan.windows.iter().zip(&reads) {
        let mut placed: Vec<Placed<'_>> = window
            .members
            .iter()
            .map(|c| Placed {
                candidate: c,
                haplotypes: c
                    .plain
                    .then(|| haplotypes(&input.variants[c.index], input.edits[c.index].as_ref()))
                    .flatten(),
            })
            .collect();
        // Two records at one position cannot be told apart by the phaser.
        let position = |p: &Placed<'_>| input.variants[p.candidate.index].pos;
        let mut positions: Vec<i64> = placed.iter().map(position).collect();
        positions.sort_unstable();
        for p in &mut placed {
            let pos = position(p);
            let first = positions.partition_point(|&x| x < pos);
            if positions.get(first + 1) == Some(&pos) {
                p.haplotypes = None;
            }
        }

        let mut spans = Vec::new();
        chains(&placed, 0, params.distance, &mut spans);
        chains(&placed, 1, params.distance, &mut spans);
        settle(&placed, &mut spans);

        for span in spans {
            match build_record(window, &placed, span, input, members, params) {
                Ok(Some(record)) => out.push(record),
                Ok(None) => {}
                Err(why) => stats.reject(why),
            }
        }
    }
    out.sort_by_key(|r| r.pos);
    stats.written = out.len() as u64;
    (out, stats)
}

#[cfg(test)]
mod tests;
