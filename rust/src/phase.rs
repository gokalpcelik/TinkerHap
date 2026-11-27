//! The read-based phasing algorithm.
//!
//! This is a literal port of `tinkerhap.py`, including its quirks, so that the
//! results match. Haplotype numbers are local to a region and start at 1.

use crate::reads::{ReadSet, SiteTable};
use anyhow::{bail, Result};
use indexmap::IndexMap;
use std::collections::{BTreeMap, HashMap};

const GRAVITY_SNP: i64 = 2;
const GRAVITY_INDEL: i64 = 1;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Haplotype {
    /// First and last site position.
    pub start: i64,
    pub end: i64,
    /// Index of the read where the haplotype began.
    pub read_idx: usize,
}

/// Haplotypes keyed by number. Numbers are inserted in ascending order, so the
/// sorted order equals the insertion order of the original dictionary.
pub type Haplotypes = BTreeMap<u32, Haplotype>;

/// A phased site from a scaffold VCF.
#[derive(Debug, Clone)]
pub struct ScaffoldSite {
    pub alleles: [Option<Box<[u8]>>; 2],
    /// `None` when the record has a missing `PS` value.
    pub id: Option<i64>,
}

fn invert(phase: u8) -> u8 {
    if phase == 2 {
        1
    } else {
        2
    }
}

fn by_linkage(phase: u8, linkage: i64) -> u8 {
    if linkage > 0 {
        phase
    } else {
        invert(phase)
    }
}

fn read_phasing(p1: i64, p2: i64) -> u8 {
    match p1.cmp(&p2) {
        std::cmp::Ordering::Greater => 1,
        std::cmp::Ordering::Less => 2,
        std::cmp::Ordering::Equal => 0,
    }
}

pub struct Phaser<'a> {
    sites: &'a SiteTable,
    max_depth: i64,
    phase_count: u8,
    pub haplotypes: Haplotypes,
    /// Number of the haplotype currently being built.
    pub haplotype_no: u32,
    start: i64,
    end: i64,
    read_idx: usize,
}

impl<'a> Phaser<'a> {
    pub fn new(sites: &'a SiteTable, max_depth: i64) -> Self {
        Phaser {
            sites,
            max_depth,
            phase_count: 0,
            haplotypes: Haplotypes::new(),
            haplotype_no: 1,
            start: 0,
            end: 0,
            read_idx: 0,
        }
    }

    fn current(&self) -> Haplotype {
        Haplotype {
            start: self.start,
            end: self.end,
            read_idx: self.read_idx,
        }
    }

    fn new_haplotype(&mut self, read_idx: usize) {
        if self.start > 0 {
            self.haplotypes.insert(self.haplotype_no, self.current());
            self.haplotype_no += 1;
        }
        self.phase_count = 0;
        self.start = 0;
        self.end = 0;
        self.read_idx = read_idx;
    }

    fn increase_score(&mut self, set: &mut ReadSet, idx: usize, phasing: u8, gravity: i64) {
        self.phase_count = self.phase_count.max(phasing);
        let read = &mut set.reads[idx];
        if phasing == 1 {
            read.p1 += gravity;
        } else {
            read.p2 += gravity;
        }
    }

    /// Update the phase scores of two linked reads.
    fn link_reads(&mut self, set: &mut ReadSet, i1: usize, i2: usize, linkage: i64) {
        let gravity = linkage.abs();
        let (r1p1, r1p2) = (set.reads[i1].p1, set.reads[i1].p2);
        let (r2p1, r2p2) = (set.reads[i2].p1, set.reads[i2].p2);

        let mut ph1 = read_phasing(r1p1, r1p2);
        let mut ph2 = read_phasing(r2p1, r2p2);

        if ph1 == 0 && ph2 == 0 {
            if self.start > 0 && set.reads[i1].start > self.end {
                self.new_haplotype(i1);
            }
            ph1 = 1;
            ph2 = by_linkage(ph1, linkage);
        } else if ph1 == 0 {
            ph1 = by_linkage(ph2, linkage);
            ph2 = by_linkage(ph1, linkage);
        } else if ph2 == 0 {
            ph2 = by_linkage(ph1, linkage);
            ph1 = by_linkage(ph2, linkage);
        } else if linkage > 0 {
            if ph1 != ph2 {
                if ph1 == 1 && r1p1 < r2p2 {
                    ph1 = 2;
                } else if ph1 == 2 && r1p2 < r2p1 {
                    ph1 = 1;
                }
            }
            ph2 = ph1;
        } else {
            if ph1 == ph2 {
                if (ph1 == 1 && r1p1 < r2p1) || (ph1 == 2 && r1p2 < r2p2) {
                    ph1 = 2;
                    ph2 = 1;
                } else {
                    ph2 = invert(ph1);
                }
            }
            let p2 = invert(ph1);
            ph1 = invert(ph2);
            ph2 = p2;
        }

        self.increase_score(set, i1, ph1, gravity);
        self.increase_score(set, i2, ph2, gravity);
    }

    /// Linkage score between two reads over their shared sites.
    fn linkage(&self, set: &ReadSet, i1: usize, i2: usize) -> i64 {
        let (r1, r2) = (&set.reads[i1], &set.reads[i2]);
        if r1.start > r2.end || r1.end < r2.start {
            return 0;
        }
        let (a, b) = (set.calls(r1), set.calls(r2));
        let (mut i, mut j, mut linked) = (0, 0, 0);
        while i < a.len() && j < b.len() {
            match a[i].site().cmp(&b[j].site()) {
                std::cmp::Ordering::Less => i += 1,
                std::cmp::Ordering::Greater => j += 1,
                std::cmp::Ordering::Equal => {
                    let gravity = if self.sites.get(a[i].site()).snp {
                        GRAVITY_SNP
                    } else {
                        GRAVITY_INDEL
                    };
                    if a[i].code() == b[j].code() {
                        linked += gravity;
                    } else {
                        linked -= gravity;
                    }
                    i += 1;
                    j += 1;
                }
            }
        }
        linked
    }

    fn phase_read(&mut self, set: &mut ReadSet, i1: usize) {
        let end = set.reads[i1].end;
        let mut compared: i64 = 0;
        for i2 in i1 + 1..set.reads.len() {
            if set.reads[i2].start > end {
                break;
            }
            compared += 1;
            if compared > self.max_depth {
                break;
            }
            let linkage = self.linkage(set, i1, i2);
            if linkage != 0 {
                self.link_reads(set, i1, i2, linkage);
            }
        }

        let phasing = read_phasing(set.reads[i1].p1, set.reads[i1].p2);
        set.reads[i1].hp = phasing;
        set.reads[i1].ht = self.haplotype_no;

        if phasing != 0 {
            let read = &set.reads[i1];
            if self.start == 0 || self.start > read.start {
                self.start = read.start;
            }
            self.end = self.end.max(read.end);
            if self.read_idx == 0 {
                self.read_idx = i1;
            }
        } else if self.phase_count >= 2 {
            self.new_haplotype(i1);
        }
    }

    /// First pass: phase reads from their linkage at heterozygous sites.
    /// `set.reads` must be sorted by start.
    pub fn phase_by_htz(&mut self, set: &mut ReadSet) {
        for i in 0..set.reads.len() {
            self.phase_read(set, i);
        }
        if self.start > 0 {
            self.haplotypes.insert(self.haplotype_no, self.current());
        }
    }

    /// Move reads of `ht2` into `ht1`, flipping them if `direction < 1`.
    fn merge_direction(
        &mut self,
        set: &mut ReadSet,
        ht1: u32,
        ht2: u32,
        direction: i64,
    ) -> Result<()> {
        let (Some(&h1), Some(&h2)) = (self.haplotypes.get(&ht1), self.haplotypes.get(&ht2)) else {
            return Ok(());
        };

        let mut found = false;
        for read in set.reads.iter_mut().skip(h2.read_idx) {
            if read.ht == ht2 {
                found = true;
                read.ht = ht1;
                if direction < 1 && read.hp != 0 {
                    read.hp = invert(read.hp);
                }
            } else if found && h2.end < read.start + 50 {
                break;
            }
        }

        if h2.end < h1.start {
            bail!("Unclear how to merge haplotypes {ht1} and {ht2} of this region");
        }
        self.haplotypes.insert(ht1, Haplotype { end: h2.end, ..h1 });
        self.haplotypes.remove(&ht2);
        Ok(())
    }

    /// Use mate pairs (same name, opposite strand) to merge haplotypes.
    pub fn phase_by_pair_ends(&mut self, set: &mut ReadSet) -> Result<PairResult> {
        // Haplotype -> later haplotype -> direction; outer order matters.
        let mut merging: IndexMap<u32, HashMap<u32, i64>> = IndexMap::new();
        let mut errors = Vec::new();
        let (groups, mates) = mate_groups(set);

        let reads = &mut set.reads;
        for (i1, mate_group) in mates.iter().enumerate() {
            let Some(mate_group) = *mate_group else {
                continue;
            };
            for &i2 in &groups[mate_group] {
                let i2 = i2 as usize;
                let (ht1, hp1) = (reads[i1].ht, reads[i1].hp);
                let (ht2, hp2) = (reads[i2].ht, reads[i2].hp);

                if hp1 != hp2 && ht1 == ht2 {
                    if hp1 == 0 {
                        reads[i1].hp = hp2;
                    } else if hp2 == 0 {
                        reads[i2].hp = hp1;
                    } else {
                        errors.push(i1);
                    }
                }

                if ht1 != ht2 && hp1 != 0 && hp2 != 0 {
                    let direction = if hp1 == hp2 { 1 } else { -1 };
                    *merging
                        .entry(ht1.min(ht2))
                        .or_default()
                        .entry(ht1.max(ht2))
                        .or_insert(0) += direction;
                }
            }
        }

        let candidates = merging.len();
        self.merge_haplotypes(set, merging)?;
        Ok(PairResult { candidates, errors })
    }

    fn merge_haplotypes(
        &mut self,
        set: &mut ReadSet,
        mut merging: IndexMap<u32, HashMap<u32, i64>>,
    ) -> Result<()> {
        for i in 0..merging.len() {
            let ht1 = *merging.get_index(i).expect("index in range").0;
            let mut ht2 = ht1 + 1;
            while let Some(&direction) = merging[&ht1].get(&ht2) {
                if direction == 0 {
                    break;
                }
                let sign = direction.signum();
                self.merge_direction(set, ht1, ht2, direction)?;
                if let Some(next) = merging.get_mut(&ht2) {
                    let next = std::mem::take(next);
                    let inner = &mut merging[&ht1];
                    for (key, value) in next {
                        *inner.entry(key).or_insert(0) += value * sign;
                    }
                }
                ht2 += 1;
            }
        }
        Ok(())
    }

    /// Link haplotypes using a phased scaffold. Re-sorts the reads by
    /// `(haplotype, start)`; later steps rely on that order.
    /// Returns the scaffold id assigned to each haplotype.
    pub fn phase_by_scaffold(
        &mut self,
        set: &mut ReadSet,
        scaffold: &HashMap<i64, ScaffoldSite>,
    ) -> Result<HashMap<u32, i64>> {
        let mut assigned = HashMap::new();
        if set.reads.is_empty() {
            return Ok(assigned);
        }
        set.reads.sort_by_key(|r| (r.ht, r.start));

        let mut current_ht = set.reads[0].ht;
        let mut prev_ht = 0;
        let mut prev_score: i64 = 0;
        let mut score: i64 = 0;
        let mut scaffold_id: i64 = 0;
        // The last haplotype group is never evaluated.
        for i in 0..set.reads.len() {
            let (ht, hp) = (set.reads[i].ht, set.reads[i].hp);
            if current_ht != ht {
                if score != 0 && scaffold_id != 0 {
                    assigned.insert(current_ht, scaffold_id);
                }
                // The original also "flips" the haplotype when score < 0, but
                // never stores the result, so there is nothing to do.
                if prev_score != 0 && score != 0 {
                    assigned.insert(current_ht, scaffold_id);
                    self.merge_direction(set, prev_ht, current_ht, 1)?;
                } else {
                    prev_ht = current_ht;
                }
                prev_score = score;
                score = 0;
                scaffold_id = 0;
                current_ht = set.reads[i].ht;
            }

            for call in set.calls(&set.reads[i]) {
                let site = self.sites.get(call.site());
                let Some(phased) = scaffold.get(&site.pos) else {
                    continue;
                };
                let Some(id) = phased.id else {
                    bail!("scaffold record at position {} has no PS value", site.pos);
                };
                scaffold_id = scaffold_id.max(id);
                let allele = &site.alleles[call.code()];
                // An unphased read (hp 0) compares against the last allele.
                let same = if hp == 1 { 0 } else { 1 };
                let other = if hp == 2 { 0 } else { 1 };
                if phased.alleles[same].as_ref() == Some(allele) {
                    score += 1;
                } else if phased.alleles[other].as_ref() == Some(allele) {
                    score -= 1;
                }
            }
        }
        Ok(assigned)
    }
}

pub struct PairResult {
    /// Number of haplotypes with merge candidates.
    pub candidates: usize,
    /// Read indices at which conflicting mates were seen.
    pub errors: Vec<usize>,
}

/// Group reads by (name, strand). Returns the groups and, for every read, the
/// group holding its mates (same name, opposite strand).
fn mate_groups(set: &ReadSet) -> (Vec<Vec<u32>>, Vec<Option<usize>>) {
    let mut ids: HashMap<(&[u8], bool), usize> = HashMap::with_capacity(set.reads.len());
    let mut groups: Vec<Vec<u32>> = Vec::new();
    for (i, read) in set.reads.iter().enumerate() {
        let id = *ids
            .entry((set.name(read), read.reverse))
            .or_insert_with(|| {
                groups.push(Vec::new());
                groups.len() - 1
            });
        groups[id].push(i as u32);
    }
    let mates = set
        .reads
        .iter()
        .map(|read| ids.get(&(set.name(read), !read.reverse)).copied())
        .collect();
    (groups, mates)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reads::Call;

    fn sites(n: i64) -> SiteTable {
        let mut t = SiteTable::default();
        for i in 0..n {
            t.push(100 + i * 10, b"A", b"C").unwrap();
        }
        t
    }

    #[test]
    fn links_reads_into_two_phases() {
        let t = sites(3);
        let mut set = ReadSet::default();
        let c = |s, a| Call::new(s, a);
        set.push(b"r0", false, &[c(0, 0), c(1, 0)], &t);
        set.push(b"r1", false, &[c(0, 1), c(1, 1)], &t);
        set.push(b"r2", false, &[c(1, 0), c(2, 0)], &t);
        let mut p = Phaser::new(&t, 100);
        p.phase_by_htz(&mut set);
        let hp: Vec<u8> = set.reads.iter().map(|r| r.hp).collect();
        assert_eq!(hp, [1, 2, 1]);
        assert!(set.reads.iter().all(|r| r.ht == 1));
        assert_eq!(p.haplotypes[&1].start, 100);
        assert_eq!(p.haplotypes[&1].end, 120);
    }
}
