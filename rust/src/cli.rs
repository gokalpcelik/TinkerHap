//! Command-line parsing compatible with the original `argparse` interface:
//! unknown arguments are ignored and unambiguous abbreviations are accepted.

use anyhow::{anyhow, bail, Result};

pub const APP_NAME: &str = "TinkerHap";
pub const APP_DESC: &str =
    "Read-Based Phasing Algorithm with Integrated Multi-Method Support for Enhanced Accuracy";
pub const APP_VERSION: &str = env!("CARGO_PKG_VERSION");
pub const APP_URL: &str = "https://github.com/DZeevi-Lab/TinkerHap";

#[derive(Debug, Clone)]
pub struct Options {
    pub sample_id: String,
    pub vcf_in: String,
    pub vcf_scaffold: String,
    pub vcf_out: Option<String>,
    pub bam_in: String,
    pub bam_out: String,
    pub region: String,
    pub bed_in: String,
    pub bed_out: String,
    pub log_file: String,
    pub pair_end: bool,
    pub min_mapq: i64,
    pub max_depth: i64,
    pub quiet: bool,
    pub reference: Option<String>,
    pub threads: usize,
    pub tmp_dir: Option<String>,
    /// Output for merged variants; enables merging.
    pub mnv_out: Option<String>,
    pub mnv: crate::mnv::Params,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            sample_id: String::new(),
            vcf_in: String::new(),
            vcf_scaffold: String::new(),
            vcf_out: None,
            bam_in: String::new(),
            bam_out: String::new(),
            region: String::new(),
            bed_in: String::new(),
            bed_out: String::new(),
            log_file: String::new(),
            pair_end: true,
            min_mapq: 20,
            max_depth: 100,
            quiet: false,
            reference: None,
            threads: std::thread::available_parallelism().map_or(1, |n| n.get()),
            tmp_dir: None,
            mnv_out: None,
            mnv: crate::mnv::Params {
                distance: 2,
                max_length: 50,
                min_reads: 3,
                min_fraction: 0.8,
                min_bq: 10,
            },
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Key {
    Help,
    Sample,
    VcfIn,
    VcfScaffold,
    VcfOut,
    BamIn,
    BamOut,
    Region,
    BedIn,
    BedOut,
    LogFile,
    NoPairEnd,
    MinMapq,
    MaxDepth,
    Quiet,
    Reference,
    Threads,
    TmpDir,
    MnvOut,
    Window,
    MnvMaxLength,
    MnvMinReads,
    MnvMinFraction,
    MnvMinBq,
}

struct Spec {
    key: Key,
    short: &'static str,
    long: &'static str,
    /// Metavariable; `None` for flags.
    value: Option<&'static str>,
    help: &'static str,
}

macro_rules! spec {
    ($key:ident, $short:expr, $long:expr, $value:expr, $help:expr) => {
        Spec {
            key: Key::$key,
            short: $short,
            long: $long,
            value: $value,
            help: $help,
        }
    };
}

/// Options of the original tool.
const ORIGINAL: &[Spec] = &[
    spec!(Help, "-h", "--help", None, "Show this help message and exit"),
    spec!(Sample, "-s", "--sample", Some("SAMPLE_ID"), "Sample ID to phase (must exists in BAM and VCF)"),
    spec!(VcfIn, "-vi", "--vcf-in", Some("VCF"), "Input VCF file (required, indexed)"),
    spec!(VcfScaffold, "-vs", "--vcf-scaffold", Some("VCF"), "Input phased files for scaffolding"),
    spec!(VcfOut, "-vo", "--vcf-out", Some("VCF"), "Output phased VCF file"),
    spec!(BamIn, "-bi", "--bam-in", Some("BAM"), "Input BAM or CRAM file (required, indexed)"),
    spec!(BamOut, "-bo", "--bam-out", Some("BAM"), "Output BAM file, or CRAM if it ends in .cram (4 files will be created = one containing all read, 2 for each phase, and 1 for unphased reads)"),
    spec!(Region, "-r", "--region", Some("REGION"), "Region specified as specified as: RNAME[:STARTPOS[-ENDPOS]]"),
    spec!(BedIn, "-ei", "--bed-in", Some("BED"), "Input BED file with regions to phase. Takes precedence over --region"),
    spec!(BedOut, "-eo", "--bed-out", Some("BED"), "Output BED file where haplotypes will be saved"),
    spec!(LogFile, "-l", "--log-file", Some("FILE"), "Output log file"),
    spec!(NoPairEnd, "-no-pe", "--no-pair-end", None, "Don't use pair-end based haplotype merging"),
    spec!(MinMapq, "-fmq", "--filter-map-quality", Some("N"), "Minimum mapping quality to process (default: 20)"),
    spec!(MaxDepth, "-md", "--max-depth", Some("N"), "Maximum reads depth to examine (default: 100)"),
    spec!(Quiet, "-q", "--quiet", None, "Quiet mode - don't output anything to console"),
];

/// Options added by this port. Abbreviations prefer the original options.
const ADDED: &[Spec] = &[
    spec!(
        Reference,
        "-T",
        "--reference",
        Some("FASTA"),
        "Reference FASTA for CRAM input and output"
    ),
    spec!(
        Threads,
        "-@",
        "--threads",
        Some("N"),
        "Worker threads (default: all CPUs)"
    ),
    spec!(
        TmpDir,
        "",
        "--tmp-dir",
        Some("DIR"),
        "Directory for temporary files used with --bam-out (default: next to the output)"
    ),
    spec!(
        MnvOut,
        "",
        "--mnv-out",
        Some("VCF"),
        "Also merge nearby PASS variants confirmed by phasing and reads into MNP/complex records, written to this file (needs --reference)"
    ),
    spec!(
        Window,
        "",
        "--window",
        Some("N"),
        "Merging: largest distance between merged changes, 1 = adjacent (default: 2)"
    ),
    spec!(MnvMaxLength, "", "--mnv-max-length", Some("N"), "Longest merged REF or ALT (default: 50)"),
    spec!(MnvMinReads, "", "--mnv-min-reads", Some("N"), "Fragments needed for each merged ALT (default: 3)"),
    spec!(MnvMinFraction, "", "--mnv-min-fraction", Some("F"), "Share of fragments that must support the merged ALTs (default: 0.8)"),
    spec!(MnvMinBq, "", "--mnv-min-bq", Some("N"), "Lowest base quality counted for merged records (default: 10)"),
];

pub fn help() -> String {
    let mut out = format!(
        "{APP_NAME} - {APP_DESC}. Version {APP_VERSION} (Rust)\n\n\
         usage: tinkerhap -vi VCF -bi BAM [options]\n\noptions:\n"
    );
    for s in ORIGINAL.iter().chain(ADDED) {
        let names: Vec<String> = [s.short, s.long]
            .iter()
            .filter(|n| !n.is_empty())
            .map(|n| match s.value {
                Some(v) => format!("{n} {v}"),
                None => n.to_string(),
            })
            .collect();
        out.push_str(&format!("  {}\n        {}\n", names.join(", "), s.help));
    }
    out.push_str(&format!("\nFor more info visit {APP_URL}\n"));
    out
}

/// An option's value written in the same argument.
struct Attached {
    text: String,
    /// It was separated by `=`.
    equals: bool,
}

/// What one argument means.
enum Token {
    /// Not an option: it can be the value of the option before it.
    Value,
    Unknown,
    Ambiguous(Vec<&'static str>),
    Known(Found),
}

struct Found {
    spec: &'static Spec,
    /// The spelling that matched.
    name: &'static str,
    attached: Option<Attached>,
}

fn exact(name: &str) -> Option<(&'static Spec, &'static str)> {
    ORIGINAL.iter().chain(ADDED).find_map(|s| {
        [s.short, s.long]
            .into_iter()
            .find(|n| !n.is_empty() && *n == name)
            .map(|n| (s, n))
    })
}

/// Options of `table` that `arg` abbreviates, or that it starts with when they
/// are a dash and one letter (`-rchr1`).
fn partial(table: &'static [Spec], arg: &str) -> Vec<Found> {
    let (prefix, after_equals) = match arg.split_once('=') {
        Some((p, v)) => (p, Some(v)),
        None => (arg, None),
    };
    let equals = || {
        after_equals.map(|v| Attached {
            text: v.to_string(),
            equals: true,
        })
    };
    let long = arg.starts_with("--");
    let split = arg.char_indices().nth(2).map_or(arg.len(), |(i, _)| i);
    let (letter, rest) = arg.split_at(split);

    let mut out = Vec::new();
    for spec in table {
        for name in [spec.short, spec.long] {
            if name.is_empty() || name.starts_with("--") != long {
                continue;
            }
            if !long && name == letter {
                out.push(Found {
                    spec,
                    name,
                    attached: Some(Attached {
                        text: rest.to_string(),
                        equals: false,
                    }),
                });
            } else if name.starts_with(prefix) {
                out.push(Found {
                    spec,
                    name,
                    attached: equals(),
                });
            }
        }
    }
    out
}

/// `argparse`'s reading of one argument. Options of the original tool take
/// precedence over added ones, so every original abbreviation keeps working.
fn classify(arg: &str) -> Token {
    if !arg.starts_with('-') {
        return Token::Value;
    }
    if let Some((spec, name)) = exact(arg) {
        return Token::Known(Found {
            spec,
            name,
            attached: None,
        });
    }
    if arg.len() == 1 {
        return Token::Value;
    }
    if let Some((before, value)) = arg.split_once('=') {
        if let Some((spec, name)) = exact(before) {
            return Token::Known(Found {
                spec,
                name,
                attached: Some(Attached {
                    text: value.to_string(),
                    equals: true,
                }),
            });
        }
    }
    for table in [ORIGINAL, ADDED] {
        let mut found = partial(table, arg);
        match found.len() {
            0 => {}
            1 => return Token::Known(found.remove(0)),
            _ => return Token::Ambiguous(found.iter().map(|f| f.name).collect()),
        }
    }
    // Negative numbers and anything containing a space are values.
    let digits = arg[1..].strip_prefix('.').unwrap_or(&arg[1..]);
    if digits.starts_with(|c: char| c.is_ascii_digit()) || arg.contains(' ') {
        return Token::Value;
    }
    Token::Unknown
}

fn parse_int(name: &str, value: &str) -> Result<i64> {
    value
        .trim()
        .replace('_', "")
        .parse()
        .map_err(|_| anyhow!("argument {name}: invalid int value: '{value}'"))
}

fn bounded(name: &str, value: &str, low: i64, high: i64) -> Result<i64> {
    let n = parse_int(name, value)?;
    if !(low..=high).contains(&n) {
        bail!("argument {name}: must be between {low} and {high}");
    }
    Ok(n)
}

pub enum Parsed {
    Help,
    Run {
        options: Box<Options>,
        ignored: Vec<String>,
        /// Merge settings were given without `--mnv-out`.
        mnv_unused: bool,
    },
}

/// Options collected so far.
#[derive(Default)]
struct Builder {
    options: Options,
    have_vcf: bool,
    have_bam: bool,
    /// A merge setting was given.
    mnv_tuned: bool,
}

impl Builder {
    /// Apply one option. Returns `true` for `--help`.
    fn apply(&mut self, spec: &Spec, value: String) -> Result<bool> {
        match spec.key {
            Key::Help => return Ok(true),
            Key::Sample => self.options.sample_id = value,
            Key::VcfIn => {
                self.options.vcf_in = value;
                self.have_vcf = true;
            }
            Key::VcfScaffold => self.options.vcf_scaffold = value,
            Key::VcfOut => self.options.vcf_out = Some(value),
            Key::BamIn => {
                self.options.bam_in = value;
                self.have_bam = true;
            }
            Key::BamOut => self.options.bam_out = value,
            Key::Region => self.options.region = value,
            Key::BedIn => self.options.bed_in = value,
            Key::BedOut => self.options.bed_out = value,
            Key::LogFile => self.options.log_file = value,
            Key::NoPairEnd => self.options.pair_end = false,
            Key::MinMapq => self.options.min_mapq = parse_int(spec.long, &value)?,
            Key::MaxDepth => self.options.max_depth = parse_int(spec.long, &value)?,
            Key::Quiet => self.options.quiet = true,
            Key::Reference => self.options.reference = Some(value),
            Key::Threads => {
                let n = parse_int(spec.long, &value)?;
                if !(1..=1024).contains(&n) {
                    bail!("argument --threads: must be between 1 and 1024");
                }
                self.options.threads = n as usize;
            }
            Key::TmpDir => self.options.tmp_dir = Some(value),
            Key::MnvOut => self.options.mnv_out = Some(value),
            Key::Window => {
                self.options.mnv.distance = bounded(spec.long, &value, 1, 50)?;
                self.mnv_tuned = true;
            }
            Key::MnvMaxLength => {
                self.options.mnv.max_length = bounded(spec.long, &value, 1, 1000)? as usize;
                self.mnv_tuned = true;
            }
            Key::MnvMinReads => {
                self.options.mnv.min_reads = bounded(spec.long, &value, 1, 1_000_000)? as u32;
                self.mnv_tuned = true;
            }
            Key::MnvMinFraction => {
                self.options.mnv.min_fraction = value
                    .trim()
                    .parse()
                    .ok()
                    .filter(|f| (0.0..=1.0).contains(f))
                    .ok_or_else(|| {
                        anyhow!("argument {}: must be a number from 0 to 1", spec.long)
                    })?;
                self.mnv_tuned = true;
            }
            Key::MnvMinBq => {
                self.options.mnv.min_bq = bounded(spec.long, &value, 0, 93)? as u8;
                self.mnv_tuned = true;
            }
        }
        Ok(false)
    }
}

pub fn parse(args: impl IntoIterator<Item = String>) -> Result<Parsed> {
    let mut builder = Builder::default();
    let mut ignored = Vec::new();
    let mut args = args.into_iter().peekable();

    while let Some(arg) = args.next() {
        if arg == "--" {
            ignored.extend(args.by_ref());
            break;
        }
        let mut found = match classify(&arg) {
            Token::Known(found) => found,
            Token::Ambiguous(names) => {
                bail!("ambiguous option: {arg} could match {}", names.join(", "))
            }
            Token::Value | Token::Unknown => {
                ignored.push(arg);
                continue;
            }
        };
        // Loops only over stacked one-letter flags, as in `-qr chr1`.
        loop {
            let Found {
                spec,
                name,
                attached,
            } = found;
            if spec.value.is_some() {
                let value = match attached {
                    Some(a) => a.text,
                    None => match args.next_if(|a| matches!(classify(a), Token::Value)) {
                        Some(v) => v,
                        None => bail!("argument {}: expected one argument", spec.long),
                    },
                };
                builder.apply(spec, value)?;
                break;
            }
            let stacked = match attached {
                None => None,
                Some(a)
                    if !name.starts_with("--")
                        && !a.equals
                        && !a.text.is_empty()
                        && !a.text.starts_with('-') =>
                {
                    Some(a.text)
                }
                Some(a) => bail!(
                    "argument {}: ignored explicit argument '{}'",
                    spec.long,
                    a.text
                ),
            };
            if builder.apply(spec, String::new())? {
                return Ok(Parsed::Help);
            }
            let Some(stacked) = stacked else { break };
            let letter = stacked.chars().next().map_or(0, char::len_utf8);
            let (first, rest) = stacked.split_at(letter);
            let Some((spec, name)) = exact(&format!("-{first}")) else {
                ignored.push(format!("-{stacked}"));
                break;
            };
            let attached = (!rest.is_empty()).then(|| {
                let after_equals = rest.strip_prefix('=');
                Attached {
                    text: after_equals.unwrap_or(rest).to_string(),
                    equals: after_equals.is_some(),
                }
            });
            found = Found {
                spec,
                name,
                attached,
            };
        }
    }
    let Builder {
        options: o,
        have_vcf,
        have_bam,
        mnv_tuned,
    } = builder;

    let missing: Vec<&str> = [(have_vcf, "-vi/--vcf-in"), (have_bam, "-bi/--bam-in")]
        .iter()
        .filter(|(have, _)| !have)
        .map(|(_, name)| *name)
        .collect();
    if !missing.is_empty() {
        bail!(
            "the following arguments are required: {}",
            missing.join(", ")
        );
    }
    if o.mnv_out.is_some() && o.reference.is_none() {
        bail!("--mnv-out needs the reference FASTA (--reference)");
    }
    Ok(Parsed::Run {
        mnv_unused: mnv_tuned && o.mnv_out.is_none(),
        options: Box::new(o),
        ignored,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run(args: &str) -> Options {
        match parse(args.split_whitespace().map(String::from)).unwrap() {
            Parsed::Run { options, .. } => *options,
            Parsed::Help => panic!("help"),
        }
    }

    #[test]
    fn accepts_argparse_forms() {
        let o = run("--vcf-i=a.vcf -bi b.bam -rchr1:5-9 -fm 3 -no -q --unknown x -sNA1 --re chr2");
        assert_eq!(o.vcf_in, "a.vcf");
        assert_eq!(o.region, "chr2");
        assert_eq!(o.min_mapq, 3);
        assert!(!o.pair_end && o.quiet);
        assert_eq!(o.sample_id, "NA1");
        let o = run("-vi a -bi b --ref r.fa -@4 -md -1");
        assert_eq!(o.reference.as_deref(), Some("r.fa"));
        assert_eq!((o.threads, o.max_depth), (4, -1));
    }

    #[test]
    fn window_sets_the_merge_distance() {
        for args in ["--window 3", "--window=3", "--wind 3"] {
            let o = run(&format!("-vi a -bi b {args}"));
            assert_eq!((o.mnv.distance, o.pair_end), (3, true), "{args}");
        }
        let p = |a: &str| parse(a.split_whitespace().map(String::from)).is_err();
        assert!(p("-vi a -bi b --window 0"));
        assert!(p("-vi a -bi b --mnv-out m.vcf"));
        assert!(p("-vi a -bi b --mnv-min-fraction 2"));
    }

    #[test]
    fn dash_n_keeps_its_original_meaning() {
        // Short for -no-pe; a following number is an ignored extra argument.
        for args in ["-n", "-n 2", "-no", "-no-pe", "-n -q"] {
            let o = run(&format!("-vi a -bi b {args}"));
            assert_eq!((o.mnv.distance, o.pair_end), (2, false), "{args}");
        }
        // Unknown in argparse, so ignored.
        assert!(run("-vi a -bi b -n2").pair_end);
        let p = |a: &str| parse(a.split_whitespace().map(String::from)).is_err();
        assert!(p("-vi a -bi b -n=2"));
    }

    #[test]
    fn matches_argparse_corner_cases() {
        let o = run("-vi a -bi b -f=7 -m=9 -qrchr1 -s -1");
        assert_eq!((o.min_mapq, o.max_depth, o.quiet), (7, 9, true));
        assert_eq!((o.region.as_str(), o.sample_id.as_str()), ("chr1", "-1"));
        assert!(run("-vi a -bi b -q7").quiet);
        let help = |a: &str| {
            let parsed = parse(a.split_whitespace().map(String::from));
            matches!(parsed, Ok(Parsed::Help))
        };
        assert!(help("-h7") && help("-qh"));
        let p = |a: &str| parse(a.split_whitespace().map(String::from)).is_err();
        for args in ["-b=7", "-v=7", "-no=7", "-q=1", "-s -x", "-q-"] {
            assert!(p(&format!("-vi a -bi b {args}")), "{args}");
        }
    }

    #[test]
    fn rejects_missing_and_ambiguous() {
        let p = |a: &str| parse(a.split_whitespace().map(String::from)).is_err();
        assert!(p("-vi a"));
        assert!(p("-vi a -bi"));
        assert!(p("-vi a -bi b --vcf x"));
    }
}
