//! Reading variants of a region and deciding how each record is rewritten.

use crate::hts::{Record, TagInt, VcfReader};
use crate::phase::ScaffoldSite;
use crate::reads::{dot_pad, Call, ReadSet, SiteTable};
use anyhow::{bail, Result};
use std::collections::HashMap;
use std::ffi::CStr;

pub const PS: &CStr = c"PS";
pub const PSS: &CStr = c"PSS";

/// Which sample of the VCF is phased.
#[derive(Debug, Clone, Copy)]
pub enum SampleSel {
    First,
    Index(usize),
    /// The requested sample does not exist: records pass through untouched.
    Unknown,
}

impl SampleSel {
    pub fn resolve(reader: &VcfReader, id: &str) -> Result<SampleSel> {
        if id.is_empty() {
            return Ok(SampleSel::First);
        }
        Ok(match reader.sample_index(id)? {
            Some(i) => SampleSel::Index(i),
            None => SampleSel::Unknown,
        })
    }

    pub fn index(self) -> Option<usize> {
        match self {
            SampleSel::First => Some(0),
            SampleSel::Index(i) => Some(i),
            SampleSel::Unknown => None,
        }
    }

    fn checked(self, rec: &Record) -> Result<Option<usize>> {
        match self.index() {
            Some(i) if i < rec.n_sample() => Ok(Some(i)),
            Some(_) => bail!("VCF record at position {} has no sample column", rec.pos()),
            None => Ok(None),
        }
    }
}

/// Genotype of the phased sample, as allele indices into the record.
#[derive(Debug, Clone)]
pub struct SampleData {
    pub genotype: Vec<i32>,
    pub ps: TagInt,
    pub pss: TagInt,
}

impl SampleData {
    /// Allele index of genotype slot `i`; `None` when missing or out of range.
    fn allele_index(&self, i: usize, n_alleles: usize) -> Option<usize> {
        let a = (self.genotype[i] >> 1) - 1;
        usize::try_from(a).ok().filter(|&a| a < n_alleles)
    }

    /// Whether every allele after the first is marked phased.
    fn phased(&self) -> bool {
        !self.genotype.is_empty() && self.genotype.iter().skip(1).all(|g| g & 1 != 0)
    }
}

/// Record fields used for merging nearby variants.
#[derive(Debug, Clone, Default)]
pub struct MergeInfo {
    /// FILTER is exactly `PASS`.
    pub pass: bool,
    pub qual: Option<f32>,
    pub gq: Option<i32>,
}

#[derive(Debug, Clone)]
pub struct Variant {
    pub pos: i64,
    /// REF followed by the ALT alleles.
    pub alleles: Vec<Box<[u8]>>,
    pub sample: Option<SampleData>,
    /// Filled only when merged variants were requested.
    pub merge: Option<MergeInfo>,
}

impl Variant {
    /// The first two genotype alleles, if both are called. Mirrors the
    /// evaluation order (and failure cases) of the original.
    fn called_pair<'a>(&'a self, sample: &SampleData) -> Result<Option<(&'a [u8], &'a [u8])>> {
        let mut pair = [None, None];
        for (i, slot) in pair.iter_mut().enumerate() {
            if i >= sample.genotype.len() {
                bail!(
                    "record at position {} has a genotype with fewer than two alleles",
                    self.pos
                );
            }
            *slot = sample
                .allele_index(i, self.alleles.len())
                .map(|a| &*self.alleles[a]);
            if slot.is_none() {
                return Ok(None);
            }
        }
        Ok(pair[0].zip(pair[1]))
    }
}

/// Variants of one region.
pub struct RegionVariants {
    pub records: Vec<Record>,
    pub variants: Vec<Variant>,
    pub sites: SiteTable,
}

/// `PS`/`PSS` are only needed when new phase values are decided.
fn sample_data(
    reader: &mut VcfReader,
    rec: &Record,
    idx: usize,
    with_tags: bool,
) -> Result<SampleData> {
    let genotype = reader.genotype(rec, idx);
    let (ps, pss) = if with_tags {
        (
            reader.format_int(rec, PS, idx)?,
            reader.format_int(rec, PSS, idx)?,
        )
    } else {
        (TagInt::Absent, TagInt::Absent)
    };
    Ok(SampleData { genotype, ps, pss })
}

/// What to keep from each record beyond what phasing needs.
#[derive(Debug, Clone, Copy)]
pub struct Wanted {
    /// The records themselves, to be written out again.
    pub records: bool,
    /// The input `PS`/`PSS` values.
    pub tags: bool,
    /// [`MergeInfo`].
    pub merge: bool,
}

/// Load all records overlapping `[start, stop)` and collect heterozygous sites.
pub fn read_region(
    reader: &mut VcfReader,
    sample: SampleSel,
    contig: &str,
    start: i64,
    stop: i64,
    wanted: Wanted,
) -> Result<RegionVariants> {
    reader.query(contig, start, stop)?;
    let mut out = RegionVariants {
        records: Vec::new(),
        variants: Vec::new(),
        sites: SiteTable::default(),
    };
    while let Some(rec) = reader.next_record()? {
        let data = match sample.checked(&rec)? {
            Some(i) => Some(sample_data(reader, &rec, i, wanted.tags)?),
            None => None,
        };
        let merge = if wanted.merge {
            Some(MergeInfo {
                pass: reader.is_pass(&rec),
                qual: rec.qual(),
                gq: match sample.index() {
                    Some(i) => reader.optional_format_int(&rec, c"GQ", i),
                    None => None,
                },
            })
        } else {
            None
        };
        let variant = Variant {
            pos: rec.pos(),
            alleles: rec.alleles(),
            sample: data,
            merge,
        };
        if !rec.qual_is_zero() {
            if let Some(data) = &variant.sample {
                if let Some((a0, a1)) = variant.called_pair(data)? {
                    if a0 != a1 {
                        out.sites.push(variant.pos, a0, a1)?;
                    }
                }
            }
        }
        out.variants.push(variant);
        if wanted.records {
            out.records.push(rec);
        }
    }
    Ok(out)
}

/// Load the phased heterozygous sites of a scaffold VCF.
pub fn read_scaffold(
    path: &str,
    sample_id: &str,
    contig: &str,
    start: i64,
    stop: i64,
) -> Result<HashMap<i64, ScaffoldSite>> {
    let mut reader = VcfReader::open(path)?;
    reader.load_index(path)?;
    let sample = SampleSel::resolve(&reader, sample_id)?;
    reader.query(contig, start, stop)?;
    let mut out = HashMap::new();
    while let Some(rec) = reader.next_record()? {
        let Some(idx) = sample.checked(&rec)? else {
            continue;
        };
        let data = SampleData {
            genotype: reader.genotype(&rec, idx),
            ps: reader.format_int(&rec, PS, idx)?,
            pss: TagInt::Absent,
        };
        if !data.phased() {
            continue;
        }
        if data.genotype.len() < 2 {
            bail!(
                "scaffold record at position {} has a genotype with fewer than two alleles",
                rec.pos()
            );
        }
        let alleles = rec.alleles();
        let get = |i| data.allele_index(i, alleles.len()).map(|a| &*alleles[a]);
        let (a0, a1) = (get(0), get(1));
        if a0 == a1 {
            continue;
        }
        let Some(a0) = a0 else {
            bail!(
                "scaffold record at position {} has a half-missing phased genotype",
                rec.pos()
            );
        };
        let id = match data.ps {
            TagInt::Absent => Some(1),
            TagInt::Missing => None,
            TagInt::Value(v) => Some(i64::from(v)),
        };
        out.insert(
            rec.pos(),
            ScaffoldSite {
                alleles: [Some(dot_pad(a0)), a1.map(Into::into)],
                id,
            },
        );
    }
    Ok(out)
}

/// A `PS` value before the region's haplotype offset is known.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PhaseSet {
    Missing,
    /// Taken verbatim (input value, or the literal 0).
    Literal(i32),
    /// A haplotype number local to the region.
    Local(u32),
}

impl PhaseSet {
    pub fn resolve(self, offset: u32) -> Option<i32> {
        match self {
            PhaseSet::Missing => None,
            PhaseSet::Literal(v) => Some(v),
            PhaseSet::Local(n) => Some((n + offset) as i32),
        }
    }
}

/// New FORMAT values for one record.
#[derive(Debug, Clone)]
pub struct Edit {
    pub genotype: Vec<i32>,
    pub ps: PhaseSet,
    /// `PSS` value to set, if the record's haplotype has a scaffold id.
    pub pss: Option<i32>,
    /// The record was returned to its input genotype (single-record phase set).
    pub reverted: bool,
}

/// Format both alleles against the reference length (dots fill deletions).
fn fill_del(allele: &[u8], reference: &[u8]) -> Vec<u8> {
    if allele == reference && reference.len() > 1 {
        return allele[..1].to_vec();
    }
    let mut v = allele.to_vec();
    let width = (1 + reference.len()).saturating_sub(allele.len());
    if v.len() < width {
        v.resize(width, b'.');
    }
    v
}

/// Genotype values for a list of allele strings: each maps to the first record
/// allele with the same text.
fn encode(variant: &Variant, alleles: &[Option<&[u8]>], phased: bool) -> Vec<i32> {
    alleles
        .iter()
        .enumerate()
        .map(|(i, allele)| {
            let value = allele
                .and_then(|s| variant.alleles.iter().position(|a| **a == *s))
                .map_or(0, |a| ((a as i32) + 1) << 1);
            value | i32::from(phased && i > 0)
        })
        .collect()
}

struct Assigner<'a> {
    set: &'a ReadSet,
    sites: &'a SiteTable,
    scaffold_ids: &'a HashMap<u32, i64>,
    reads_start: usize,
    prev_phasing: (usize, usize),
}

impl Assigner<'_> {
    /// Count allele 0/1 occurrences per read phase, and report the haplotype of
    /// the last phased read covering the site.
    fn count_alleles(&mut self, variant: &Variant, pair: [&[u8]; 2]) -> ([[u64; 2]; 2], u32) {
        let bam_pos = variant.pos - 1;
        let mut counts = [[0u64; 2]; 2];
        let mut first = true;
        let mut haplotype = 0;
        let reference: &[u8] = &variant.alleles[0];
        let alleles = [fill_del(pair[0], reference), fill_del(pair[1], reference)];
        let site = self.sites.find(variant.pos);

        for idx in self.reads_start..self.set.reads.len() {
            let read = &self.set.reads[idx];
            if read.start - 1 > bam_pos {
                break;
            }
            if read.end + self.set.max_read_size < bam_pos {
                continue;
            }
            if first {
                self.reads_start = idx;
                first = false;
            }
            if read.hp == 0 {
                continue;
            }
            let Some(site) = site else { continue };
            let calls = self.set.calls(read);
            let Ok(at) = calls.binary_search_by_key(&site, |c: &Call| c.site()) else {
                continue;
            };
            let allele: &[u8] = &self.sites.get(site).alleles[calls[at].code()];

            haplotype = read.ht;

            let allele_no = match alleles.iter().position(|a| a == allele) {
                Some(n) => n,
                None => usize::from(alleles[0].first() == reference.first()),
            };
            counts[allele_no][usize::from(read.hp) - 1] += 1;
        }
        (counts, haplotype)
    }

    /// Phase one heterozygous genotype.
    fn phase_het(&mut self, variant: &Variant, data: &SampleData, pair: [&[u8]; 2]) -> Edit {
        let (c, haplotype) = self.count_alleles(variant, pair);

        let ratio = |a: [u64; 2]| {
            if a[1] == 0 {
                (a[0] + 1) as f64
            } else {
                a[0] as f64 / a[1] as f64
            }
        };
        let (ratio0, ratio1) = (ratio(c[0]), ratio(c[1]));

        let mut chosen = (usize::from(ratio0 <= 1.0), usize::from(ratio1 <= 1.0));
        if chosen.0 == chosen.1 {
            chosen = if ratio0 > ratio1 {
                (0, 1)
            } else if ratio0 == 0.0 && ratio1 > 0.0 {
                (1, 0)
            } else if (c[0] == [0, 0]) || (c[1] == [0, 0]) {
                // An allele was never seen: keep the previous orientation.
                self.prev_phasing
            } else if c[0][0] > c[1][0] {
                (0, 1)
            } else if c[0][0] < c[1][0] {
                (1, 0)
            } else {
                self.prev_phasing
            };
        }
        self.prev_phasing = chosen;
        debug_assert!(data.genotype.len() >= 2);

        let phase = [Some(pair[chosen.0]), Some(pair[chosen.1])];
        Edit {
            genotype: encode(variant, &phase, haplotype != 0),
            ps: if haplotype > 0 {
                PhaseSet::Local(haplotype)
            } else {
                PhaseSet::Missing
            },
            pss: self.scaffold_ids.get(&haplotype).map(|&v| v as i32),
            reverted: false,
        }
    }
}

/// Original values of a record that may have to be restored.
struct Pending {
    index: usize,
    genotype: Vec<i32>,
    ps: PhaseSet,
}

/// Decide the new values of every record in the region (`None`: unchanged).
///
/// A phase set seen on only one record is reverted to the original genotype.
pub fn assign_phases(
    variants: &[Variant],
    sites: &SiteTable,
    set: &ReadSet,
    scaffold_ids: &HashMap<u32, i64>,
) -> Result<Vec<Option<Edit>>> {
    let mut assigner = Assigner {
        set,
        sites,
        scaffold_ids,
        reads_start: 0,
        prev_phasing: (0, 1),
    };
    let mut edits: Vec<Option<Edit>> = Vec::with_capacity(variants.len());
    let mut current = PhaseSet::Missing;
    let mut pending: Option<Pending> = None;
    // `None` stands for a missing PSS value.
    let mut last_pss: Option<i32> = Some(0);
    let mut last_pss_haplotype = PhaseSet::Literal(0);

    let revert = |edits: &mut Vec<Option<Edit>>, p: Pending| {
        let variant = &variants[p.index];
        let data = variant
            .sample
            .as_ref()
            .expect("pending records have a sample");
        let alleles: Vec<Option<&[u8]>> = (0..p.genotype.len())
            .map(|i| {
                data.allele_index(i, variant.alleles.len())
                    .map(|a| &*variant.alleles[a])
            })
            .collect();
        let edit = edits[p.index]
            .as_mut()
            .expect("pending records were edited");
        edit.genotype = encode(variant, &alleles, data.phased());
        edit.ps = p.ps;
        edit.reverted = true;
    };

    for (index, variant) in variants.iter().enumerate() {
        let Some(data) = &variant.sample else {
            edits.push(None);
            continue;
        };
        let Some((a0, a1)) = variant.called_pair(data)? else {
            edits.push(None);
            continue;
        };

        let mut original_ps = match data.ps {
            TagInt::Value(v) => PhaseSet::Literal(v),
            _ => PhaseSet::Missing,
        };

        let edit = if a0 == a1 {
            Edit {
                // Only the phase flag changes.
                genotype: data
                    .genotype
                    .iter()
                    .enumerate()
                    .map(|(i, &g)| if i > 0 { g | 1 } else { g })
                    .collect(),
                ps: current,
                pss: None,
                reverted: false,
            }
        } else {
            assigner.phase_het(variant, data, [a0, a1])
        };
        let ps = edit.ps;
        // The PSS value now on the record: newly set, else the input's.
        let pss: Option<Option<i32>> = match (edit.pss, data.pss) {
            (Some(v), _) => Some(Some(v)),
            (None, TagInt::Value(v)) => Some(Some(v)),
            (None, TagInt::Missing) => Some(None),
            (None, TagInt::Absent) => None,
        };
        edits.push(Some(edit));

        if ps == PhaseSet::Missing {
            continue;
        }
        if let Some(pss) = pss {
            if last_pss != pss {
                last_pss = pss;
                last_pss_haplotype = ps;
            }
            original_ps = last_pss_haplotype;
        }
        if current == ps {
            // A second record confirms the pending one.
            pending = None;
        } else {
            current = ps;
            if let Some(p) = pending.take() {
                revert(&mut edits, p);
            }
            pending = Some(Pending {
                index,
                genotype: data.genotype.clone(),
                ps: original_ps,
            });
        }
    }
    if let Some(p) = pending.take() {
        revert(&mut edits, p);
    }
    Ok(edits)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn deletions_are_filled() {
        assert_eq!(fill_del(b"CA", b"CA"), b"C");
        assert_eq!(fill_del(b"C", b"CAT"), b"C..");
        assert_eq!(fill_del(b"CAT", b"C"), b"CAT");
        assert_eq!(fill_del(b"C", b"C"), b"C");
    }

    #[test]
    fn allele_strings_map_to_first_match() {
        let v = Variant {
            pos: 1,
            alleles: vec![b"A"[..].into(), b"C"[..].into(), b"A"[..].into()],
            sample: None,
            merge: None,
        };
        assert_eq!(encode(&v, &[Some(b"C"), Some(b"A")], false), [4, 2]);
        assert_eq!(encode(&v, &[None, Some(b"C")], true), [0, 5]);
    }
}
