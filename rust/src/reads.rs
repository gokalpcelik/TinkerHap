//! Loading reads and extracting their alleles at heterozygous sites.

use crate::hts::BamFields;
use anyhow::{bail, Result};

/// Marker for a query base without a reference position (insert or soft clip).
pub const NO_POS: i64 = -1;

const FLAG_UNMAPPED: u16 = 0x4;
const FLAG_REVERSE: u16 = 0x10;

/// A heterozygous site: the two genotype alleles as used for read matching.
#[derive(Debug, Clone)]
pub struct Site {
    /// 1-based VCF position.
    pub pos: i64,
    /// The first allele is dot-padded when longer than one base (deletions).
    pub alleles: [Box<[u8]>; 2],
    pub snp: bool,
}

/// Heterozygous sites of one region, sorted by position.
#[derive(Debug, Default)]
pub struct SiteTable {
    sites: Vec<Site>,
}

impl SiteTable {
    /// Add a site; positions arrive in ascending order and the last one wins.
    pub fn push(&mut self, pos: i64, a0: &[u8], a1: &[u8]) -> Result<()> {
        let first: Box<[u8]> = dot_pad(a0);
        let snp = first.len() == 1 && a1.len() == 1;
        let site = Site {
            pos,
            alleles: [first, a1.into()],
            snp,
        };
        match self.sites.last_mut() {
            Some(last) if last.pos == pos => *last = site,
            Some(last) if last.pos > pos => {
                // Cannot happen with an indexed (sorted) VCF.
                bail!("VCF records are not sorted at position {pos}")
            }
            _ => self.sites.push(site),
        }
        Ok(())
    }

    pub fn len(&self) -> usize {
        self.sites.len()
    }

    pub fn get(&self, idx: usize) -> &Site {
        &self.sites[idx]
    }

    pub fn find(&self, pos: i64) -> Option<usize> {
        self.sites.binary_search_by_key(&pos, |s| s.pos).ok()
    }

    fn first_at_or_after(&self, pos: i64) -> usize {
        self.sites.partition_point(|s| s.pos < pos)
    }
}

/// `allele[0] + "." * (len - 1)` for alleles longer than one base.
pub fn dot_pad(allele: &[u8]) -> Box<[u8]> {
    if allele.len() > 1 {
        let mut v = vec![b'.'; allele.len()];
        v[0] = allele[0];
        v.into_boxed_slice()
    } else {
        allele.into()
    }
}

/// An observed allele of a read: site index plus which of the two alleles.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Call(u32);

impl Call {
    pub fn new(site: usize, code: usize) -> Call {
        Call(((site as u32) << 1) | code as u32)
    }

    pub fn site(self) -> usize {
        (self.0 >> 1) as usize
    }

    pub fn code(self) -> usize {
        (self.0 & 1) as usize
    }
}

/// A read that covers at least one heterozygous site.
#[derive(Debug, Clone, Default)]
pub struct Read {
    /// Position of the first covered site.
    pub start: i64,
    /// Position of the last covered site.
    pub end: i64,
    pub p1: i64,
    pub p2: i64,
    /// Local haplotype number (offset is applied when results are written).
    pub ht: u32,
    pub hp: u8,
    pub reverse: bool,
    /// Index in file order among the kept reads of the region.
    pub ordinal: u32,
    calls_at: usize,
    calls_len: u32,
    name_at: usize,
    name_len: u32,
}

/// Reads of a region together with their allele calls and names.
#[derive(Debug, Default)]
pub struct ReadSet {
    pub reads: Vec<Read>,
    calls: Vec<Call>,
    names: Vec<u8>,
    /// Largest reference span among the kept reads.
    pub max_read_size: i64,
}

impl ReadSet {
    /// Append a read; `calls` must be non-empty and sorted by site.
    pub fn push(&mut self, name: &[u8], reverse: bool, calls: &[Call], sites: &SiteTable) {
        let read = Read {
            start: sites.get(calls[0].site()).pos,
            end: sites.get(calls[calls.len() - 1].site()).pos,
            reverse,
            ordinal: self.reads.len() as u32,
            calls_at: self.calls.len(),
            calls_len: calls.len() as u32,
            name_at: self.names.len(),
            name_len: name.len() as u32,
            ..Read::default()
        };
        self.calls.extend_from_slice(calls);
        self.names.extend_from_slice(name);
        self.reads.push(read);
    }

    pub fn calls(&self, read: &Read) -> &[Call] {
        &self.calls[read.calls_at..read.calls_at + read.calls_len as usize]
    }

    pub fn name(&self, read: &Read) -> &[u8] {
        &self.names[read.name_at..read.name_at + read.name_len as usize]
    }

    /// Append the reads of a following chunk, keeping file order.
    pub fn append(&mut self, other: ReadSet) -> Result<()> {
        if self.reads.len() + other.reads.len() > u32::MAX as usize {
            bail!("too many reads in one region");
        }
        let (calls_base, names_base) = (self.calls.len(), self.names.len());
        let ordinal_base = self.reads.len() as u32;
        self.reads.extend(other.reads.into_iter().map(|mut r| {
            r.calls_at += calls_base;
            r.name_at += names_base;
            r.ordinal += ordinal_base;
            r
        }));
        self.calls.extend(other.calls);
        self.names.extend(other.names);
        self.max_read_size = self.max_read_size.max(other.max_read_size);
        Ok(())
    }
}

/// Reference position of every query base (pysam
/// `get_reference_positions(full_length=True)`).
pub fn reference_positions(pos: i64, cigar: &[u32], out: &mut Vec<i64>) {
    out.clear();
    let mut pos = pos;
    for &c in cigar {
        let len = (c >> 4) as usize;
        match c & 0xf {
            // M, =, X
            0 | 7 | 8 => {
                out.extend((pos..).take(len));
                pos += len as i64;
            }
            // I, S
            1 | 4 => out.extend(std::iter::repeat_n(NO_POS, len)),
            // D, N
            2 | 3 => pos += len as i64,
            _ => {}
        }
    }
}

/// Whether [`reference_positions`] would return a non-empty list.
fn has_query_bases(cigar: &[u32]) -> bool {
    cigar
        .iter()
        .any(|&c| matches!(c & 0xf, 0 | 1 | 4 | 7 | 8) && c >> 4 > 0)
}

/// Binary search for `position` in a sorted list containing gaps, starting at
/// `start`. Returns the index if found, and the index to resume from.
pub fn idx_from_positions(
    positions: &[i64],
    position: i64,
    start: usize,
) -> (Option<usize>, usize) {
    let mut low = start as isize;
    let mut high = positions.len() as isize - 1;
    let at = |i: isize| positions[i as usize];

    while low <= high {
        let mut mid = (low + high) / 2;
        let mut value = at(mid);

        if value == NO_POS {
            let (mut left, mut right) = (mid - 1, mid + 1);
            while left >= low && at(left) == NO_POS {
                left -= 1;
            }
            while right <= high && at(right) == NO_POS {
                right += 1;
            }

            if left >= low && at(left) != NO_POS {
                mid = left;
            } else if right <= high && at(right) != NO_POS {
                mid = right;
            } else {
                return (None, mid as usize);
            }
            value = at(mid);
        }

        if value == position {
            return (Some(mid as usize), mid as usize);
        }

        if value > position {
            high = mid - 1;
        } else {
            low = mid + 1;
        }
    }

    (None, low as usize)
}

/// Base `i` of a 4-bit packed sequence.
#[inline]
fn base(seq: &[u8], i: usize) -> u8 {
    const BASES: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
    let nibble = (seq[i >> 1] >> ((!i & 1) << 2)) & 0xf;
    BASES[nibble as usize]
}

/// The allele a read shows at query index `idx`: the base, any following
/// inserted or clipped bases, and dots for a following deletion.
fn get_allele(seq: &[u8], positions: &[i64], mut idx: usize, out: &mut Vec<u8>) {
    out.clear();
    out.push(base(seq, idx));
    while idx + 1 < positions.len() {
        if positions[idx + 1] == NO_POS {
            out.push(base(seq, idx + 1));
            idx += 1;
        } else {
            if positions[idx] != NO_POS {
                let gap = positions[idx + 1] - positions[idx] - 1;
                out.extend(std::iter::repeat_n(b'.', gap.max(0) as usize));
            }
            break;
        }
    }
}

/// Reusable per-thread buffers plus the filters applied while reading.
pub struct ReadCollector<'a> {
    sites: &'a SiteTable,
    min_mapq: i64,
    max_depth: i64,
    prev_loci: i64,
    same_loci: i64,
    positions: Vec<i64>,
    allele: Vec<u8>,
    calls: Vec<Call>,
}

impl<'a> ReadCollector<'a> {
    pub fn new(sites: &'a SiteTable, min_mapq: i64, max_depth: i64) -> Self {
        ReadCollector {
            sites,
            min_mapq,
            max_depth,
            prev_loci: -1,
            same_loci: 0,
            positions: Vec::new(),
            allele: Vec::new(),
            calls: Vec::new(),
        }
    }

    /// Process the next read in file order. Returns `true` if it was kept.
    pub fn add(&mut self, read: &BamFields<'_>, out: &mut ReadSet) -> Result<bool> {
        if i64::from(read.mapq) < self.min_mapq {
            return Ok(false);
        }
        if !has_query_bases(read.cigar) {
            return Ok(false);
        }

        if self.prev_loci == read.pos {
            self.same_loci += 1;
            if self.same_loci > self.max_depth {
                return Ok(false);
            }
        } else {
            self.prev_loci = read.pos;
            self.same_loci = 0;
        }

        let first = self.sites.first_at_or_after(read.pos);
        if first >= self.sites.len() {
            return Ok(false);
        }
        if read.flag & FLAG_UNMAPPED != 0 {
            // pysam reports no reference end for such reads and the tool stops.
            bail!(
                "read {} is flagged unmapped but has a CIGAR string",
                String::from_utf8_lossy(read.qname)
            );
        }
        if self.sites.get(first).pos > read.end {
            return Ok(false);
        }

        reference_positions(read.pos, read.cigar, &mut self.positions);
        self.calls.clear();
        let mut last_idx = 0;
        for site_idx in first..self.sites.len() {
            let site = self.sites.get(site_idx);
            if site.pos > read.end {
                break;
            }
            let (idx, next) = idx_from_positions(&self.positions, site.pos - 1, last_idx);
            last_idx = next;
            let Some(idx) = idx else { continue };
            if self.positions.len() > read.seq_len {
                bail!(
                    "read {} has no sequence matching its CIGAR string",
                    String::from_utf8_lossy(read.qname)
                );
            }
            get_allele(read.seq, &self.positions, idx, &mut self.allele);
            if let Some(code) = site.alleles.iter().position(|a| **a == *self.allele) {
                self.calls.push(Call::new(site_idx, code));
            }
        }

        if self.calls.is_empty() {
            return Ok(false);
        }
        out.max_read_size = out.max_read_size.max(read.end - read.pos);
        out.push(
            read.qname,
            read.flag & FLAG_REVERSE != 0,
            &self.calls,
            self.sites,
        );
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cig(ops: &[(u32, u32)]) -> Vec<u32> {
        ops.iter().map(|&(len, op)| (len << 4) | op).collect()
    }

    #[test]
    fn positions_match_pysam() {
        // 2H3S2M1I1D2M1N2P1=1X2S at 0-based position 3
        let c = cig(&[
            (2, 5),
            (3, 4),
            (2, 0),
            (1, 1),
            (1, 2),
            (2, 0),
            (1, 3),
            (2, 6),
            (1, 7),
            (1, 8),
            (2, 4),
        ]);
        let mut out = Vec::new();
        reference_positions(3, &c, &mut out);
        assert_eq!(out, [-1, -1, -1, 3, 4, -1, 6, 7, 9, 10, -1, -1]);
    }

    #[test]
    fn search_skips_gaps() {
        let p = [-1, -1, 10, 11, -1, -1, 12, 15, -1];
        for (i, &v) in p.iter().enumerate() {
            if v != NO_POS {
                assert_eq!(idx_from_positions(&p, v, 0).0, Some(i));
            }
        }
        assert_eq!(idx_from_positions(&p, 13, 0).0, None);
        assert_eq!(idx_from_positions(&[-1, -1, -1], 5, 0), (None, 1));
        assert_eq!(idx_from_positions(&p, 99, 9), (None, 9));
    }

    #[test]
    fn allele_includes_inserts_and_deletions() {
        // Sequence ACGTA packed as 4-bit codes.
        let seq = [0x12, 0x48, 0x10];
        let mut out = Vec::new();
        get_allele(&seq, &[5, -1, -1, 6, 9], 0, &mut out);
        assert_eq!(out, b"ACG"); // insert; no dots after an insert
        get_allele(&seq, &[5, -1, -1, 6, 9], 3, &mut out);
        assert_eq!(out, b"T.."); // deletion
        get_allele(&seq, &[5, 6, 7, -1, -1], 2, &mut out);
        assert_eq!(out, b"GTA"); // trailing soft clip
    }

    #[test]
    fn deletion_sites_are_dot_padded() {
        assert_eq!(&*dot_pad(b"CAT"), b"C..");
        assert_eq!(&*dot_pad(b"C"), b"C");
    }
}
