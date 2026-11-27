//! Read evidence for merged variants.
//!
//! While the reads are loaded, the part of each alignment that overlaps a
//! candidate window is stored. After phasing, those pieces are compared with
//! the haplotype sequences of the proposed records to get `DP` and `AD`.
//! This is independent of the reads the phaser uses.

use crate::hts::BamFields;
use std::collections::HashMap;

/// Unmapped, secondary, QC-fail and duplicate reads are not counted.
const EXCLUDED_FLAGS: u16 = 0x4 | 0x100 | 0x200 | 0x400;

/// Most reads stored per window, taken in file order.
pub const MAX_WINDOW_DEPTH: usize = 8000;

/// Reference range (0-based, inclusive) whose alignment is kept for a window.
#[derive(Debug, Clone, Copy)]
pub struct ClipRange {
    pub first: i64,
    pub last: i64,
}

const OP_MATCH: u32 = 0;
const OP_INS: u32 = 1;
const OP_DEL: u32 = 2;

/// One clipped alignment.
#[derive(Debug, Clone, Copy)]
struct Observation {
    window: u32,
    /// Reference position of the first (aligned) base of the clip.
    ref_start: i64,
    name_at: usize,
    name_len: u32,
    bases_at: usize,
    bases_len: u32,
    ops_at: usize,
    ops_len: u32,
}

/// Clipped alignments of a chunk or region, stored in shared buffers.
#[derive(Debug, Default)]
pub struct Observations {
    items: Vec<Observation>,
    names: Vec<u8>,
    bases: Vec<u8>,
    quals: Vec<u8>,
    ops: Vec<u32>,
    depth: HashMap<u32, usize>,
}

/// Base `i` of a 4-bit packed sequence.
fn base(seq: &[u8], i: usize) -> u8 {
    const BASES: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
    BASES[usize::from((seq[i >> 1] >> ((!i & 1) << 2)) & 0xf)]
}

impl Observations {
    /// Store the pieces of `read` that overlap any window. `windows` must be
    /// sorted, with both `first` and `last` ascending.
    pub fn observe(&mut self, read: &BamFields<'_>, min_mapq: i64, windows: &[ClipRange]) {
        if read.flag & EXCLUDED_FLAGS != 0
            || i64::from(read.mapq) < min_mapq
            || read.seq_len == 0
            || read.cigar.is_empty()
        {
            return;
        }
        let from = windows.partition_point(|w| w.last < read.pos);
        for (i, w) in windows.iter().enumerate().skip(from) {
            if w.first >= read.end {
                break;
            }
            self.clip(read, i as u32, *w);
        }
    }

    fn clip(&mut self, read: &BamFields<'_>, window: u32, range: ClipRange) {
        let depth = self.depth.entry(window).or_insert(0);
        if *depth >= MAX_WINDOW_DEPTH {
            return;
        }
        let ops_at = self.ops.len();
        let (mut reference, mut query) = (read.pos, 0usize);
        // Query range and reference start of the clip.
        let mut kept: Option<(usize, usize, i64)> = None;
        // Insertions and deletions are only kept between two aligned blocks.
        let mut pending: Vec<u32> = Vec::new();
        for &c in read.cigar {
            let (len, op) = ((c >> 4) as usize, c & 0xf);
            match op {
                0 | 7 | 8 => {
                    let lo = range.first.max(reference);
                    let hi = (range.last + 1).min(reference + len as i64);
                    if lo < hi {
                        let q_lo = query + (lo - reference) as usize;
                        let q_hi = query + (hi - reference) as usize;
                        match &mut kept {
                            Some(k) => {
                                self.ops.append(&mut pending);
                                k.1 = q_hi;
                            }
                            None => kept = Some((q_lo, q_hi, lo)),
                        }
                        self.ops.push((((hi - lo) as u32) << 4) | OP_MATCH);
                    }
                    reference += len as i64;
                    query += len;
                }
                1 => {
                    if kept.is_some() {
                        pending.push(((len as u32) << 4) | OP_INS);
                    }
                    query += len;
                }
                2 | 3 => {
                    if kept.is_some() {
                        pending.push(((len as u32) << 4) | OP_DEL);
                    }
                    reference += len as i64;
                }
                4 => query += len,
                _ => {}
            }
            if reference > range.last {
                break;
            }
        }
        let Some((q_lo, q_hi, ref_start)) = kept else {
            return;
        };
        if q_hi > read.seq_len || q_hi > read.qual.len() {
            self.ops.truncate(ops_at);
            return;
        }
        *depth += 1;
        let obs = Observation {
            window,
            ref_start,
            name_at: self.names.len(),
            name_len: read.qname.len() as u32,
            bases_at: self.bases.len(),
            bases_len: (q_hi - q_lo) as u32,
            ops_at,
            ops_len: (self.ops.len() - ops_at) as u32,
        };
        self.names.extend_from_slice(read.qname);
        self.bases.extend((q_lo..q_hi).map(|i| base(read.seq, i)));
        self.quals.extend_from_slice(&read.qual[q_lo..q_hi]);
        self.items.push(obs);
    }

    /// Append the observations of a following chunk.
    pub fn append(&mut self, other: Observations) {
        let (names, bases, ops) = (self.names.len(), self.bases.len(), self.ops.len());
        self.items.extend(other.items.into_iter().map(|mut o| {
            o.name_at += names;
            o.bases_at += bases;
            o.ops_at += ops;
            o
        }));
        self.names.extend(other.names);
        self.bases.extend(other.bases);
        self.quals.extend(other.quals);
        self.ops.extend(other.ops);
    }

    /// Group by window, keeping file order and the depth limit.
    pub fn by_window(&self, n_windows: usize) -> Vec<Vec<u32>> {
        let mut out = vec![Vec::new(); n_windows];
        for (i, o) in self.items.iter().enumerate() {
            let group: &mut Vec<u32> = &mut out[o.window as usize];
            if group.len() < MAX_WINDOW_DEPTH {
                group.push(i as u32);
            }
        }
        out
    }

    /// Bases and qualities strictly between the two anchor positions, if both
    /// are aligned in this piece.
    fn between(&self, o: &Observation, left: i64, right: i64) -> Option<(&[u8], &[u8])> {
        let (mut reference, mut query) = (o.ref_start, 0usize);
        let (mut q_left, mut q_right) = (None, None);
        for &c in &self.ops[o.ops_at..o.ops_at + o.ops_len as usize] {
            let (len, op) = ((c >> 4) as i64, c & 0xf);
            match op {
                OP_MATCH => {
                    if (reference..reference + len).contains(&left) {
                        q_left = Some(query + (left - reference) as usize);
                    }
                    if (reference..reference + len).contains(&right) {
                        q_right = Some(query + (right - reference) as usize);
                    }
                    reference += len;
                    query += len as usize;
                }
                OP_INS => query += len as usize,
                _ => reference += len,
            }
        }
        let (a, b) = (q_left? + 1, q_right?);
        let bases = &self.bases[o.bases_at..o.bases_at + o.bases_len as usize];
        let quals = &self.quals[o.bases_at..o.bases_at + o.bases_len as usize];
        Some((&bases[a..b], &quals[a..b]))
    }

    /// Count fragments supporting each of `alleles` (index 0 is the reference),
    /// comparing the sequence between the anchors exactly.
    pub fn count(
        &self,
        members: &[u32],
        left: i64,
        right: i64,
        alleles: &[Vec<u8>],
        min_bq: u8,
    ) -> Counts {
        // `None`: some other sequence.
        let mut fragments: HashMap<&[u8], Option<Support>> = HashMap::new();
        for &i in members {
            let o = &self.items[i as usize];
            let Some((bases, quals)) = self.between(o, left, right) else {
                continue;
            };
            if quals.iter().any(|&q| q < min_bq) {
                continue;
            }
            let seen = match alleles.iter().position(|a| a == bases) {
                Some(a) => Support::Allele(a),
                None => Support::Other,
            };
            let name = &self.names[o.name_at..o.name_at + o.name_len as usize];
            fragments
                .entry(name)
                .and_modify(|prev| {
                    // Disagreeing reads of one fragment are not counted.
                    if *prev != Some(seen) {
                        *prev = None;
                    }
                })
                .or_insert(Some(seen));
        }

        let mut counts = Counts {
            depth: 0,
            alleles: vec![0; alleles.len()],
        };
        for seen in fragments.into_values().flatten() {
            counts.depth += 1;
            if let Support::Allele(a) = seen {
                counts.alleles[a] += 1;
            }
        }
        counts
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Support {
    Allele(usize),
    Other,
}

/// Fragment counts of one record.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Counts {
    /// Fragments covering both anchors.
    pub depth: u32,
    /// Fragments matching the reference and each ALT.
    pub alleles: Vec<u32>,
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pack(s: &[u8]) -> Vec<u8> {
        let code = |b| b"=ACMGRSVTWYHKDBN".iter().position(|&x| x == b).unwrap() as u8;
        s.chunks(2)
            .map(|c| (code(c[0]) << 4) | c.get(1).map_or(0, |&b| code(b)))
            .collect()
    }

    /// Add one read described by CIGAR `(len, op)` pairs.
    pub fn add(
        obs: &mut Observations,
        name: &str,
        pos: i64,
        ops: &[(u32, u32)],
        seq: &[u8],
        qual: u8,
        flag: u16,
    ) {
        let cigar: Vec<u32> = ops.iter().map(|&(l, o)| (l << 4) | o).collect();
        let span: i64 = ops
            .iter()
            .filter(|o| matches!(o.1, 0 | 2 | 3 | 7 | 8))
            .map(|o| i64::from(o.0))
            .sum();
        let packed = pack(seq);
        let quals = vec![qual; seq.len()];
        let fields = BamFields {
            pos,
            end: pos + span,
            qname: name.as_bytes(),
            cigar: &cigar,
            seq: &packed,
            qual: &quals,
            seq_len: seq.len(),
            flag,
            mapq: 60,
        };
        obs.observe(
            &fields,
            20,
            &[ClipRange {
                first: 102,
                last: 110,
            }],
        );
    }

    fn alleles(a: &[&[u8]]) -> Vec<Vec<u8>> {
        a.iter().map(|s| s.to_vec()).collect()
    }

    #[test]
    fn counts_between_anchors() {
        let mut o = Observations::default();
        // Reference from 100: ACGTACGTACGTAC; MNV GT->TG at 106..108.
        add(&mut o, "ref", 100, &[(14, 0)], b"ACGTACGTACGTAC", 30, 0);
        add(&mut o, "alt", 100, &[(14, 0)], b"ACGTACTGACGTAC", 30, 0);
        // The same change aligned as insertion plus deletion.
        add(
            &mut o,
            "alt2",
            100,
            &[(6, 0), (1, 1), (1, 0), (1, 2), (6, 0)],
            b"ACGTACTGACGTAC",
            30,
            0,
        );
        add(&mut o, "other", 100, &[(14, 0)], b"ACGTACTTACGTAC", 30, 0);
        add(&mut o, "lowq", 100, &[(14, 0)], b"ACGTACTGACGTAC", 5, 0);
        add(&mut o, "dup", 100, &[(14, 0)], b"ACGTACTGACGTAC", 30, 0x400);
        // Ends before the right anchor.
        add(&mut o, "short", 100, &[(8, 0)], b"ACGTACTG", 30, 0);
        // Soft clip reaching over the anchor does not count.
        add(
            &mut o,
            "clip",
            100,
            &[(8, 0), (6, 4)],
            b"ACGTACTGACGTAC",
            30,
            0,
        );
        let g = o.by_window(1);
        let c = o.count(&g[0], 105, 108, &alleles(&[b"GT", b"TG"]), 10);
        assert_eq!(c.depth, 4);
        assert_eq!(c.alleles, [1, 2]);
    }

    #[test]
    fn mates_count_once_and_disagreements_drop() {
        let mut a = Observations::default();
        add(&mut a, "f1", 100, &[(14, 0)], b"ACGTACTGACGTAC", 30, 0);
        add(&mut a, "f2", 100, &[(14, 0)], b"ACGTACTGACGTAC", 30, 0);
        // Mates arriving in a later chunk.
        let mut b = Observations::default();
        add(&mut b, "f1", 101, &[(13, 0)], b"CGTACTGACGTAC", 30, 0);
        add(&mut b, "f2", 101, &[(13, 0)], b"CGTACGTACGTAC", 30, 0);
        a.append(b);
        let g = a.by_window(1);
        let c = a.count(&g[0], 105, 108, &alleles(&[b"GT", b"TG"]), 10);
        assert_eq!(c.depth, 1);
        assert_eq!(c.alleles, [0, 1]);
    }

    #[test]
    fn insertions_at_the_edges_are_included() {
        let mut o = Observations::default();
        // Insertion of GG right after position 105 (between anchors 105, 106).
        add(
            &mut o,
            "ins",
            100,
            &[(6, 0), (2, 1), (8, 0)],
            b"ACGTACGGGTACGTAC",
            30,
            0,
        );
        add(&mut o, "ref", 100, &[(14, 0)], b"ACGTACGTACGTAC", 30, 0);
        let g = o.by_window(1);
        let c = o.count(&g[0], 105, 106, &alleles(&[b"", b"GG"]), 10);
        assert_eq!(c.alleles, [1, 1]);
    }
}
