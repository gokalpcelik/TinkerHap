use super::*;
use crate::hts::{BamFields, TagInt};
use crate::vcfio::{MergeInfo, SampleData};

/// A reference without short repeats, except the A-run at 40..48.
const REFERENCE: &[u8] = b"GATCCGTAGCATGCTAGTCAGGCATCGTACGGATCTGACGAAAAAAAACTGGCATGCGTTAGCACGTCAGT";

const PARAMS: Params = Params {
    distance: 2,
    max_length: 50,
    min_reads: 3,
    min_fraction: 0.8,
    min_bq: 10,
};

#[derive(Clone, Copy)]
enum Phase {
    /// ALT on the first haplotype of phase set `n`.
    First(u32),
    Second(u32),
    Hom,
    Unphased,
}

/// A variant at 0-based `at` whose REF is taken from the reference.
fn variant(at: usize, ref_len: usize, alt: &[u8], phase: Phase) -> (Variant, Option<Edit>) {
    let (a, b, ps, phased) = match phase {
        Phase::First(n) => (1, 0, PhaseSet::Local(n), true),
        Phase::Second(n) => (0, 1, PhaseSet::Local(n), true),
        Phase::Hom => (1, 1, PhaseSet::Missing, true),
        Phase::Unphased => (0, 1, PhaseSet::Missing, false),
    };
    let encode = |a: i32, flag: bool| ((a + 1) << 1) | i32::from(flag);
    let variant = Variant {
        pos: at as i64 + 1,
        alleles: vec![REFERENCE[at..at + ref_len].into(), alt.into()],
        sample: Some(SampleData {
            genotype: vec![encode(a.min(b), false), encode(a.max(b), false)],
            ps: TagInt::Absent,
            pss: TagInt::Absent,
        }),
        merge: Some(MergeInfo {
            pass: true,
            qual: Some(30.0 + at as f32),
            gq: Some(20),
        }),
    };
    let edit = Edit {
        genotype: vec![encode(a, false), encode(b, phased)],
        ps,
        pss: None,
        reverted: false,
    };
    (variant, Some(edit))
}

/// The base after `at` in the reference, but different from it.
fn other(at: usize) -> u8 {
    match REFERENCE[at] {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    }
}

fn snv(at: usize, phase: Phase) -> (Variant, Option<Edit>) {
    variant(at, 1, &[other(at)], phase)
}

/// A full-length read: `(sequence, CIGAR)`.
type Haplotype = (Vec<u8>, Vec<(u32, u32)>);

fn reference_read() -> Haplotype {
    (REFERENCE.to_vec(), vec![(REFERENCE.len() as u32, 0)])
}

fn with_snvs(at: &[usize]) -> Haplotype {
    let mut r = reference_read();
    for &p in at {
        r.0[p] = other(p);
    }
    r
}

fn pack(s: &[u8]) -> Vec<u8> {
    let code = |b| b"=ACMGRSVTWYHKDBN".iter().position(|&x| x == b).unwrap() as u8;
    s.chunks(2)
        .map(|c| (code(c[0]) << 4) | c.get(1).map_or(0, |&b| code(b)))
        .collect()
}

struct Case {
    variants: Vec<Variant>,
    edits: Vec<Option<Edit>>,
    reads: Vec<(Haplotype, usize)>,
    region: (i64, i64),
}

impl Case {
    fn new(list: Vec<(Variant, Option<Edit>)>, reads: Vec<(Haplotype, usize)>) -> Case {
        let (variants, edits) = list.into_iter().unzip();
        Case {
            variants,
            edits,
            reads,
            region: (0, REFERENCE.len() as i64),
        }
    }

    fn run(&self) -> (Vec<Merged>, Stats) {
        let plan = Plan::build(&self.variants, &PARAMS, |s, e| {
            Ok(REFERENCE[s as usize..(e as usize).min(REFERENCE.len())].to_vec())
        })
        .unwrap();
        let mut reads = Observations::default();
        let mut n = 0;
        for ((seq, cigar), copies) in &self.reads {
            for _ in 0..*copies {
                n += 1;
                let name = format!("r{n}");
                let ops: Vec<u32> = cigar.iter().map(|&(l, o)| (l << 4) | o).collect();
                let span: i64 = cigar
                    .iter()
                    .filter(|o| o.1 == 0 || o.1 == 2)
                    .map(|o| i64::from(o.0))
                    .sum();
                let packed = pack(seq);
                let quals = vec![35; seq.len()];
                let fields = BamFields {
                    pos: 0,
                    end: span,
                    qname: name.as_bytes(),
                    cigar: &ops,
                    seq: &packed,
                    qual: &quals,
                    seq_len: seq.len(),
                    flag: 0,
                    mapq: 60,
                };
                reads.observe(&fields, 20, &plan.clips);
            }
        }
        merge(
            &plan,
            &Input {
                variants: &self.variants,
                edits: &self.edits,
                reads: &reads,
                start: self.region.0,
                end: self.region.1,
            },
            &PARAMS,
        )
    }
}

fn text(r: &Merged) -> (i64, String, [usize; 2]) {
    let alleles: Vec<String> = r
        .alleles
        .iter()
        .map(|a| String::from_utf8_lossy(a).into_owned())
        .collect();
    (r.pos, alleles.join(","), r.genotype)
}

fn string(parts: &[u8]) -> String {
    String::from_utf8_lossy(parts).into_owned()
}

#[test]
fn changes_are_trimmed() {
    let c = Change::new(10, b"GC", b"GT").unwrap();
    assert_eq!((c.start, c.end, c.alt.as_slice()), (11, 12, &b"T"[..]));
    let c = Change::new(10, b"AT", b"A").unwrap();
    assert_eq!((c.start, c.end, c.alt.as_slice()), (11, 12, &b""[..]));
    let c = Change::new(10, b"A", b"ATT").unwrap();
    assert_eq!((c.start, c.end, c.alt.as_slice()), (11, 11, &b"TT"[..]));
    assert_eq!(Change::new(10, b"A", b"A"), None);
}

#[test]
fn cis_variants_become_an_mnv() {
    let case = Case::new(
        vec![snv(10, Phase::Second(4)), snv(12, Phase::Second(4))],
        vec![(reference_read(), 5), (with_snvs(&[10, 12]), 6)],
    );
    let (r, stats) = case.run();
    assert_eq!(stats.written, 1);
    let alt = [other(10), REFERENCE[11], other(12)];
    let expected = format!("{},{}", string(&REFERENCE[10..13]), string(&alt));
    assert_eq!(text(&r[0]), (11, expected, [0, 1]));
    assert_eq!(r[0].kind(), "MNV");
    assert_eq!((r[0].depth, r[0].allele_depth.clone()), (11, vec![5, 6]));
    assert_eq!(
        (r[0].phase_set, r[0].qual, r[0].gq),
        (Some(4), Some(40.0), Some(20))
    );
    let line = r[0].line("c", 100);
    assert!(line.contains("\t0|1:20:104:11:5,6:0.545455"), "{line}");
}

#[test]
fn distance_limits_chaining() {
    let reads = || vec![(reference_read(), 5), (with_snvs(&[10, 13]), 6)];
    let list = vec![snv(10, Phase::First(1)), snv(13, Phase::First(1))];
    assert_eq!(Case::new(list, reads()).run().0.len(), 0);
}

#[test]
fn trans_variants_are_left_alone() {
    let case = Case::new(
        vec![snv(10, Phase::First(1)), snv(11, Phase::Second(1))],
        vec![(with_snvs(&[10]), 6), (with_snvs(&[11]), 6)],
    );
    let (r, stats) = case.run();
    assert!(r.is_empty());
    assert_eq!(stats.support, 0);
}

#[test]
fn reads_must_confirm_the_phase() {
    // The phasing claims cis, but the reads show the alleles apart.
    let case = Case::new(
        vec![snv(10, Phase::First(1)), snv(11, Phase::First(1))],
        vec![(with_snvs(&[10]), 6), (with_snvs(&[11]), 6)],
    );
    let (r, stats) = case.run();
    assert!(r.is_empty());
    assert_eq!(stats.support, 1);
}

#[test]
fn homozygous_and_heterozygous_give_two_alts() {
    let case = Case::new(
        vec![snv(10, Phase::Hom), snv(11, Phase::First(2))],
        vec![(with_snvs(&[10, 11]), 6), (with_snvs(&[10]), 7)],
    );
    let (r, _) = case.run();
    assert_eq!(r[0].genotype, [1, 2]);
    assert_eq!(r[0].allele_depth, [0, 6, 7]);
    assert_eq!(r[0].phase_set, Some(2));
}

#[test]
fn homozygous_pairs_are_unphased_records() {
    let reads = vec![(with_snvs(&[10, 11]), 8)];
    let case = Case::new(vec![snv(10, Phase::Hom), snv(11, Phase::Hom)], reads);
    let (r, _) = case.run();
    assert_eq!((r[0].genotype, r[0].phase_set), ([1, 1], None));
    assert!(r[0].line("c", 0).contains("\t1/1:20:.:8:0,8:1.000000"));
}

#[test]
fn reference_reads_count_against_a_homozygous_record() {
    let case = Case::new(
        vec![snv(10, Phase::Hom), snv(11, Phase::Hom)],
        vec![(with_snvs(&[10, 11]), 4), (reference_read(), 30)],
    );
    assert_eq!(case.run().1.support, 1);
}

#[test]
fn unusable_neighbours_block_a_merge() {
    for blocker in [Phase::Unphased, Phase::First(9)] {
        let case = Case::new(
            vec![
                snv(10, Phase::First(1)),
                snv(11, Phase::First(1)),
                snv(13, blocker),
            ],
            vec![(with_snvs(&[10, 11]), 6), (reference_read(), 6)],
        );
        let (r, stats) = case.run();
        assert!(r.is_empty());
        assert_eq!(stats.neighbour, 1);
    }
}

#[test]
fn reverted_and_non_pass_variants() {
    let mut list = vec![snv(10, Phase::First(1)), snv(11, Phase::First(1))];
    list[1].1.as_mut().unwrap().reverted = true;
    let reads = vec![(with_snvs(&[10, 11]), 6), (reference_read(), 6)];
    // That leaves a single usable variant, so nothing is even proposed.
    let (r, stats) = Case::new(list.clone(), reads.clone()).run();
    assert!(r.is_empty());
    assert_eq!(stats.neighbour, 0);
    // A filtered variant is simply not part of the operation.
    list[1].0.merge.as_mut().unwrap().pass = false;
    let (r, stats) = Case::new(list, reads).run();
    assert!(r.is_empty());
    assert_eq!(stats.neighbour, 0);
}

#[test]
fn snv_under_a_deletion_conflicts() {
    let case = Case::new(
        vec![
            variant(20, 3, &REFERENCE[20..21], Phase::First(1)),
            snv(22, Phase::Hom),
        ],
        vec![(reference_read(), 6)],
    );
    assert_eq!(case.run().1.conflict, 1);
}

/// SNV at 38 plus a one-base deletion in the A-run at 40..48.
fn homopolymer_case(deleted_at: u32) -> Case {
    let mut seq = REFERENCE.to_vec();
    seq[38] = other(38);
    seq.remove(deleted_at as usize);
    let rest = REFERENCE.len() as u32 - deleted_at - 1;
    let alt = (seq, vec![(deleted_at, 0), (1, 2), (rest, 0)]);
    Case::new(
        vec![
            snv(38, Phase::First(1)),
            variant(39, 2, &REFERENCE[39..40], Phase::First(1)),
        ],
        vec![(alt, 6), (reference_read(), 6)],
    )
}

#[test]
fn shifted_deletions_are_counted() {
    // Left-aligned, in the middle, and right-aligned representations.
    for deleted_at in [40, 44, 47] {
        let (r, stats) = homopolymer_case(deleted_at).run();
        assert_eq!(stats.written, 1, "deletion at {deleted_at}: {stats:?}");
        assert_eq!(r[0].allele_depth, [6, 6]);
        assert_eq!(r[0].kind(), "COMPLEX");
        assert_eq!(r[0].pos, 39);
    }
}

#[test]
fn reads_ending_inside_a_repeat_do_not_count() {
    let mut case = homopolymer_case(40);
    let short = (REFERENCE[..45].to_vec(), vec![(45, 0)]);
    case.reads.push((short, 20));
    let (r, _) = case.run();
    assert_eq!(r[0].depth, 12);
}

#[test]
fn region_boundaries_reject_partial_records() {
    let mut case = Case::new(
        vec![snv(10, Phase::First(1)), snv(11, Phase::First(1))],
        vec![(with_snvs(&[10, 11]), 6), (reference_read(), 6)],
    );
    for region in [(10, 71), (0, 11)] {
        case.region = region;
        assert_eq!(case.run().1.boundary, 1, "{region:?}");
    }
    case.region = (8, 12);
    assert_eq!(case.run().1.written, 1);
}

#[test]
fn duplicate_positions_are_unusable() {
    let case = Case::new(
        vec![
            snv(10, Phase::First(1)),
            snv(11, Phase::First(1)),
            snv(11, Phase::Second(1)),
        ],
        vec![(with_snvs(&[10, 11]), 6)],
    );
    let (r, _) = case.run();
    assert!(r.is_empty());
}

#[test]
fn multiallelic_variants_are_covered_whole() {
    // One record whose two ALTs change different bases (20 and 23).
    let (mut v, mut e) = variant(20, 4, b"", Phase::First(1));
    let mut first = REFERENCE[20..24].to_vec();
    first[0] = other(20);
    let mut second = REFERENCE[20..24].to_vec();
    second[3] = other(23);
    v.alleles = vec![
        v.alleles[0].clone(),
        first.clone().into(),
        second.clone().into(),
    ];
    v.sample.as_mut().unwrap().genotype = vec![4, 6];
    e.as_mut().unwrap().genotype = vec![4, 7];
    // A neighbour that is only close to the first ALT.
    let case = Case::new(
        vec![(v, e), snv(19, Phase::First(1))],
        vec![(with_snvs(&[19, 20]), 6), (with_snvs(&[23]), 6)],
    );
    let (r, stats) = case.run();
    assert_eq!(stats.written, 1, "{stats:?}");
    assert_eq!(r[0].genotype, [1, 2]);
    assert_eq!(r[0].allele_depth, [0, 6, 6]);
    assert_eq!((r[0].pos, r[0].alleles[0].len()), (20, 5));
}

#[test]
fn an_insertion_between_two_chains_is_written_once() {
    // Haplotype 1: SNV at 28 + insertion; haplotype 2: insertion + SNV at 30.
    let inserted = [REFERENCE[29], b'G', b'G'];
    let read = |snv_at: usize| {
        let mut seq = with_snvs(&[snv_at]).0;
        seq.splice(30..30, *b"GG");
        let rest = REFERENCE.len() as u32 - 30;
        (seq, vec![(30, 0), (2, 1), (rest, 0)])
    };
    let case = Case::new(
        vec![
            snv(28, Phase::First(1)),
            variant(29, 1, &inserted, Phase::Hom),
            snv(30, Phase::Second(1)),
        ],
        vec![(read(28), 6), (read(30), 6)],
    );
    let (r, stats) = case.run();
    assert_eq!(stats.written, 1, "{stats:?} {r:?}");
    assert_eq!(r[0].genotype, [1, 2]);
    assert_eq!(r[0].components.len(), 3);
    assert_eq!(r[0].allele_depth, [0, 6, 6]);
}

#[test]
fn wrong_reference_is_reported() {
    let mut list = vec![snv(10, Phase::Hom), snv(11, Phase::Hom)];
    list[0].0.alleles[0] = vec![other(10)].into();
    list[0].0.alleles[1] = vec![REFERENCE[10]].into();
    let case = Case::new(list, vec![]);
    let result = Plan::build(&case.variants, &PARAMS, |s, e| {
        Ok(REFERENCE[s as usize..(e as usize).min(REFERENCE.len())].to_vec())
    });
    assert!(result.unwrap_err().to_string().contains("does not match"));
}
