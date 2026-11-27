//! TinkerHap - Read-Based Phasing Algorithm with Integrated Multi-Method
//! Support for Enhanced Accuracy (Rust port of `tinkerhap.py`).

mod cli;
mod hts;
mod log;
mod mnv;
mod mnv_reads;
mod output;
mod phase;
mod pipeline;
mod reads;
mod regions;
mod vcfio;

use anyhow::{bail, Context, Result};
use cli::{Options, Parsed};
use phase::Haplotype;
use std::collections::BTreeMap;
use std::io::Write;
use std::os::unix::fs::MetadataExt;
use std::path::Path;
use std::process::ExitCode;
use std::sync::Arc;

fn save_haplotypes(path: &str, haplotypes: &BTreeMap<u32, (Haplotype, Arc<str>)>) -> Result<()> {
    let file = std::fs::File::create(path).with_context(|| format!("cannot create BED {path}"))?;
    let mut out = std::io::BufWriter::new(file);
    writeln!(out, "#chrom\tstart\tend\thaplotype")?;
    for (number, (h, contig)) in haplotypes {
        writeln!(out, "{contig}\t{}\t{}\th-{number}", h.start, h.end)?;
    }
    out.flush()?;
    Ok(())
}

fn require_file(log: &mut log::Logger, kind: &str, path: &str) -> Result<()> {
    if !Path::new(path).exists() {
        let message = format!("{kind} file does not exist ({path})");
        log.log(&message)?;
        bail!(message);
    }
    Ok(())
}

/// Header of the merged-variant VCF.
fn merged_header(vcf: &hts::VcfReader, params: &mnv::Params) -> Vec<String> {
    let mut lines = vec![
        format!("##source={} {}", cli::APP_NAME, cli::APP_VERSION),
        format!(
            "##tinkerhapMNV=<window={},max_length={},min_reads={},min_fraction={},min_bq={}>",
            params.distance,
            params.max_length,
            params.min_reads,
            params.min_fraction,
            params.min_bq
        ),
    ];
    lines.extend(
        vcf.contigs()
            .iter()
            .map(|name| match vcf.declared_length(name) {
                Some(n) => format!("##contig=<ID={name},length={n}>"),
                None => format!("##contig=<ID={name}>"),
            }),
    );
    for (id, number, kind, text) in [
        ("TYPE", "1", "String", "SNV, MNV, INDEL or COMPLEX"),
        (
            "COMPONENTS",
            ".",
            "String",
            "Merged variants as POS:REF:ALT:GT",
        ),
    ] {
        lines.push(format!(
            "##INFO=<ID={id},Number={number},Type={kind},Description=\"{text}\">"
        ));
    }
    for (id, number, kind, text) in [
        ("GT", "1", "String", "Genotype"),
        (
            "GQ",
            "1",
            "Integer",
            "Lowest genotype quality of the components",
        ),
        ("PS", "1", "Integer", "Phase set"),
        ("DP", "1", "Integer", "Fragments spanning the record"),
        (
            "AD",
            "R",
            "Integer",
            "Spanning fragments matching each allele",
        ),
        ("VAF", "A", "Float", "AD of each ALT divided by DP"),
    ] {
        lines.push(format!(
            "##FORMAT=<ID={id},Number={number},Type={kind},Description=\"{text}\">"
        ));
    }
    lines
}

/// Refuse to run if an output would overwrite one of the inputs (the split
/// alignment names make this easy to do by accident).
fn protect_inputs(o: &Options) -> Result<()> {
    let identity = |p: &str| std::fs::metadata(p).ok().map(|m| (m.dev(), m.ino()));
    let inputs: Vec<(&str, (u64, u64))> = [
        Some(o.vcf_in.as_str()),
        Some(o.bam_in.as_str()),
        Some(o.vcf_scaffold.as_str()),
        Some(o.bed_in.as_str()),
        o.reference.as_deref(),
    ]
    .into_iter()
    .flatten()
    .filter_map(|p| Some((p, identity(p)?)))
    .collect();

    let mut outputs: Vec<String> = vec![o.bed_out.clone(), o.log_file.clone()];
    outputs.extend(o.vcf_out.clone());
    if !o.bam_out.is_empty() {
        outputs.push(o.bam_out.clone());
        outputs.extend(
            output::SUFFIXES[1..]
                .iter()
                .map(|s| output::split_name(&o.bam_out, s)),
        );
    }
    if let Some(merged) = &o.mnv_out {
        let resolved = |p: &str| {
            std::fs::canonicalize(p)
                .unwrap_or_else(|_| std::path::absolute(p).unwrap_or_else(|_| p.into()))
        };
        let target = resolved(merged);
        if outputs
            .iter()
            .any(|p| !p.is_empty() && resolved(p) == target)
        {
            bail!("--mnv-out {merged} is also used for another output");
        }
        outputs.push(merged.clone());
    }
    for out in &outputs {
        let Some(id) = identity(out) else { continue };
        if let Some((input, _)) = inputs.iter().find(|(_, i)| *i == id) {
            bail!("output {out} would overwrite the input {input}");
        }
    }
    Ok(())
}

fn phase(options: &Options) -> Result<()> {
    protect_inputs(options)?;
    let mut log = log::Logger::new(&options.log_file, options.quiet);

    // The pool must outlive every file that uses it.
    let pool = pipeline::output_pool(options)?;

    require_file(&mut log, "VCF", &options.vcf_in)?;
    let template_vcf = pipeline::open_vcf(options)?;
    let sample = vcfio::SampleSel::resolve(&template_vcf, &options.sample_id)?;
    let writer = match &options.vcf_out {
        Some(path) => Some(template_vcf.writer(path, pipeline::vcf_mode(path), Some(&pool))?),
        None => None,
    };

    require_file(&mut log, "BAM", &options.bam_in)?;
    let template_sam = pipeline::check_alignment_input(options)?;

    let merged = match &options.mnv_out {
        Some(path) => {
            // Fail before any work if the reference cannot be used.
            hts::Fasta::open(options.reference.as_deref().context("no reference")?)?;
            let name = sample
                .index()
                .and_then(|i| template_vcf.sample_name(i))
                .unwrap_or_else(|| options.sample_id.clone());
            Some(hts::VcfWriter::create(
                path,
                pipeline::vcf_mode(path),
                &merged_header(&template_vcf, &options.mnv),
                &name,
                Some(&pool),
            )?)
        }
        None => None,
    };

    let (tmp, outputs) = if options.bam_out.is_empty() {
        (None, None)
    } else {
        let parent = match &options.tmp_dir {
            Some(d) => Path::new(d),
            None => Path::new(&options.bam_out)
                .parent()
                .filter(|p| !p.as_os_str().is_empty())
                .unwrap_or(Path::new(".")),
        };
        let tmp = output::TempDir::create(parent)?;
        let outputs = output::FinalOutputs::create(
            &options.bam_out,
            &template_sam,
            options.reference.as_deref(),
            &pool,
            tmp.path(),
        )?;
        (Some(tmp), Some(outputs))
    };

    let regions = if !options.bed_in.is_empty() {
        regions::parse_bed(&options.bed_in)?
    } else if !options.region.is_empty() {
        vec![regions::parse_region(&options.region)?]
    } else {
        template_vcf
            .contigs()
            .into_iter()
            .map(regions::Region::whole_contig)
            .collect()
    };

    let haplotypes = pipeline::run(
        options,
        &regions,
        sample,
        pipeline::Sinks {
            vcf: writer,
            merged,
            alignments: outputs,
            tmp: tmp.as_ref(),
            pool: &pool,
        },
        &mut log,
    )?;

    if !options.bed_out.is_empty() {
        save_haplotypes(&options.bed_out, &haplotypes)?;
    }
    Ok(())
}

fn main() -> ExitCode {
    let args = std::env::args_os()
        .skip(1)
        .map(|a| a.to_string_lossy().into_owned());
    let options = match cli::parse(args) {
        Ok(Parsed::Help) => {
            print!("{}", cli::help());
            return ExitCode::SUCCESS;
        }
        Ok(Parsed::Run {
            options,
            ignored,
            mnv_unused,
        }) => {
            if mnv_unused && !options.quiet {
                eprintln!("warning: merge settings have no effect without --mnv-out");
            }
            if !ignored.is_empty() && !options.quiet {
                eprintln!("warning: ignoring unknown arguments: {}", ignored.join(" "));
            }
            options
        }
        Err(e) => {
            eprintln!("usage: tinkerhap -vi VCF -bi BAM [options]  (see --help)");
            eprintln!("tinkerhap: error: {e}");
            return ExitCode::from(2);
        }
    };
    match phase(&options) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e:#}");
            ExitCode::FAILURE
        }
    }
}
