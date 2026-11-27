//! Multithreaded execution.
//!
//! Every region goes through four kinds of jobs run by a pool of workers:
//!
//! 1. *prepare*: read its variants and cut it into chunks;
//! 2. *load*: read the alignments of one chunk (any number in parallel);
//! 3. *phase*: run the (sequential) algorithm and decide the new VCF values;
//! 4. *emit*: tag and reorder its reads for the alignment output.
//!
//! The coordinator commits finished regions strictly in input order. That is
//! where haplotype numbers, which run across regions, are assigned.

use crate::cli::Options;
use crate::hts::{Bam, BgzfWriter, Fasta, Pool, Record, SamReader, VcfReader, VcfWriter};
use crate::log::Logger;
use crate::mnv;
use crate::mnv_reads::Observations;
use crate::output::{emit_region, FinalOutputs, Tagged, TempDir};
use crate::phase::{Haplotype, Haplotypes, Phaser};
use crate::reads::{ReadCollector, ReadSet};
use crate::regions::Region;
use crate::vcfio::{self, Edit, RegionVariants, SampleSel, Variant, Wanted, PS, PSS};
use anyhow::{anyhow, bail, Context, Result};
use std::collections::{BTreeMap, HashMap};
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::path::{Path, PathBuf};
use std::sync::mpsc;
use std::sync::{Arc, Condvar, Mutex};

const MIN_CHUNK: i64 = 1_000_000;
const MAX_CHUNK: i64 = 4_000_000;

/// Open a VCF reader with the output FORMAT fields declared.
pub fn open_vcf(o: &Options) -> Result<VcfReader> {
    let mut reader = VcfReader::open(&o.vcf_in)?;
    if !reader.has_format("PS")? {
        reader
            .add_header_line("##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">")?;
    }
    if !o.vcf_scaffold.is_empty() && !reader.has_format("PSS")? {
        reader.add_header_line(
            "##FORMAT=<ID=PSS,Number=1,Type=Integer,Description=\"Phase set by scaffold\">",
        )?;
    }
    Ok(reader)
}

fn open_sam(o: &Options) -> Result<SamReader> {
    let mut reader = SamReader::open(&o.bam_in, o.reference.as_deref())?;
    reader.load_index()?;
    Ok(reader)
}

/// A slice of a region. It owns the reads starting at `min_pos` or later that
/// overlap `[start, end)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Chunk {
    start: i64,
    end: i64,
    min_pos: i64,
}

/// Cut `[start, end)` into chunks. The first chunk also owns the reads that
/// begin before the region.
fn plan_chunks(start: i64, end: i64, contig_len: i64, threads: usize) -> Vec<Chunk> {
    let limit = end.min(contig_len).max(start);
    let size = ((limit - start) / (threads as i64 * 4)).clamp(MIN_CHUNK, MAX_CHUNK);
    let mut chunks = Vec::new();
    let mut at = start;
    while limit - at > size {
        chunks.push(Chunk {
            start: at,
            end: at + size,
            min_pos: if at == start { i64::MIN } else { at },
        });
        at += size;
    }
    chunks.push(Chunk {
        start: at,
        end,
        min_pos: if at == start { i64::MIN } else { at },
    });
    chunks
}

/// What the workers share about one prepared region.
struct RegionData {
    contig: String,
    start: i64,
    end: i64,
    tid: i32,
    variants: Vec<Variant>,
    sites: crate::reads::SiteTable,
    /// Candidate windows for merging, when requested.
    merge: Option<mnv::Plan>,
}

struct Prepared {
    data: RegionData,
    records: Vec<Record>,
    chunks: Vec<Chunk>,
}

struct Loaded {
    set: ReadSet,
    spill: Option<PathBuf>,
    observations: Observations,
}

struct PhaseInput {
    data: Arc<RegionData>,
    parts: Vec<ReadSet>,
    observations: Observations,
}

/// Size of the haplotype map at some stage, as needed to compute the global
/// count once the region's offset is known.
#[derive(Debug, Clone, Copy, Default)]
struct HapCount {
    len: usize,
    has_first: bool,
}

impl HapCount {
    fn of(h: &Haplotypes) -> HapCount {
        HapCount {
            len: h.len(),
            has_first: h.contains_key(&1),
        }
    }
}

struct PairLog {
    candidates: usize,
    count: HapCount,
    /// (read name with strand, start) of conflicting mates.
    errors: Vec<(String, i64)>,
}

struct Phased {
    contig: String,
    start: i64,
    end: i64,
    n_reads: usize,
    n_sites: usize,
    max_read_size: i64,
    after_htz: HapCount,
    pairs: Option<PairLog>,
    after_scaffold: Option<HapCount>,
    haplotypes: Haplotypes,
    /// Haplotype numbers consumed by this region.
    advance: u32,
    order: Vec<Tagged>,
    edits: Option<Vec<Option<Edit>>>,
    merged: Vec<mnv::Merged>,
    merge_stats: mnv::Stats,
}

enum Job {
    Prepare(Region),
    Load(Arc<RegionData>, Chunk),
    Phase(PhaseInput),
    Emit {
        spills: Vec<PathBuf>,
        order: Vec<Tagged>,
        offset: u32,
    },
}

impl Job {
    /// Lower runs first.
    fn priority(&self) -> u8 {
        match self {
            Job::Emit { .. } => 0,
            Job::Phase(_) => 1,
            Job::Prepare(_) => 2,
            Job::Load(..) => 3,
        }
    }
}

enum Done {
    Prepared(usize, Box<Option<Prepared>>),
    Loaded(usize, usize, Loaded),
    Phased(usize, Box<Phased>),
    Emitted(usize, [PathBuf; 4]),
    Failed(anyhow::Error),
}

#[derive(Default)]
struct QueueState {
    jobs: BTreeMap<(u8, usize, usize), Job>,
    closed: bool,
}

#[derive(Default)]
struct Queue {
    state: Mutex<QueueState>,
    ready: Condvar,
}

impl Queue {
    fn push(&self, region: usize, chunk: usize, job: Job) {
        let key = (job.priority(), region, chunk);
        self.state.lock().expect("queue lock").jobs.insert(key, job);
        self.ready.notify_one();
    }

    fn pop(&self) -> Option<((u8, usize, usize), Job)> {
        let mut s = self.state.lock().expect("queue lock");
        loop {
            if s.closed {
                return None;
            }
            if let Some(next) = s.jobs.pop_first() {
                return Some(next);
            }
            s = self.ready.wait(s).expect("queue lock");
        }
    }

    fn close(&self) {
        let mut s = self.state.lock().expect("queue lock");
        s.closed = true;
        s.jobs.clear();
        self.ready.notify_all();
    }
}

/// Read-only context of the workers.
struct Shared<'a> {
    options: &'a Options,
    write_vcf: bool,
    /// Whether nearby variants are merged into a separate output.
    merge: bool,
    /// Directory for temporary files; `Some` when reads are written out.
    tmp: Option<&'a Path>,
    shard_mode: &'static str,
    pool: &'a Pool,
}

/// Per-thread file handles, opened on first use.
#[derive(Default)]
struct Worker {
    vcf: Option<(VcfReader, SampleSel)>,
    sam: Option<SamReader>,
    fasta: Option<Fasta>,
}

impl Worker {
    fn vcf(&mut self, o: &Options) -> Result<&mut (VcfReader, SampleSel)> {
        if self.vcf.is_none() {
            let mut reader = open_vcf(o)?;
            reader.load_index(&o.vcf_in)?;
            let sample = SampleSel::resolve(&reader, &o.sample_id)?;
            self.vcf = Some((reader, sample));
        }
        Ok(self.vcf.as_mut().expect("just opened"))
    }

    fn sam(&mut self, shared: &Shared<'_>) -> Result<&mut SamReader> {
        if self.sam.is_none() {
            let mut reader = open_sam(shared.options)?;
            if shared.tmp.is_none() {
                reader.phasing_fields_only(shared.merge)?;
            }
            self.sam = Some(reader);
        }
        Ok(self.sam.as_mut().expect("just opened"))
    }

    fn prepare(&mut self, shared: &Shared<'_>, region: &Region) -> Result<Option<Prepared>> {
        let o = shared.options;
        let wanted = Wanted {
            records: shared.write_vcf,
            // Merging needs the new phases even without a phased VCF.
            tags: shared.write_vcf || shared.merge,
            merge: shared.merge,
        };
        let (reader, sample) = self.vcf(o)?;
        let start = region.start.unwrap_or(0);
        let end = match region.end {
            Some(e) => e,
            None => reader.contig_length(&region.contig)?,
        };
        let stop = end.checked_add(189).context("region end is too large")?;
        let RegionVariants {
            records,
            variants,
            sites,
        } = vcfio::read_region(reader, *sample, &region.contig, start, stop, wanted)?;
        if variants.is_empty() {
            return Ok(None);
        }
        let merge = if shared.merge {
            Some(self.merge_plan(o, &region.contig, &variants)?)
        } else {
            None
        };

        let threads = o.threads;
        let sam = self.sam(shared)?;
        let tid = sam.contig_id(&region.contig)?;
        if start < 0 || end < start {
            bail!("invalid coordinates: start ({start}) > stop ({end}) or negative");
        }
        let chunks = plan_chunks(start, end, sam.contig_length(tid), threads);
        Ok(Some(Prepared {
            data: RegionData {
                contig: region.contig.clone(),
                start,
                end,
                tid,
                variants,
                sites,
                merge,
            },
            records,
            chunks,
        }))
    }

    fn merge_plan(&mut self, o: &Options, contig: &str, variants: &[Variant]) -> Result<mnv::Plan> {
        if self.fasta.is_none() {
            let path = o.reference.as_deref().context("no reference FASTA")?;
            self.fasta = Some(Fasta::open(path)?);
        }
        let fasta = self.fasta.as_mut().expect("just opened");
        mnv::Plan::build(variants, &o.mnv, |start, end| {
            fasta.fetch(contig, start, end)
        })
    }

    fn load(
        &mut self,
        shared: &Shared<'_>,
        data: &RegionData,
        chunk: Chunk,
        region: usize,
        index: usize,
    ) -> Result<Loaded> {
        let o = shared.options;
        let sam = self.sam(shared)?;
        let mut set = ReadSet::default();
        let mut spill: Option<(BgzfWriter, PathBuf)> = None;
        let mut collector = ReadCollector::new(&data.sites, o.min_mapq, o.max_depth);
        let mut observations = Observations::default();
        let mut rec = Bam::new()?;
        sam.query(data.tid, chunk.start, chunk.end)?;
        while sam.read(&mut rec)? {
            let fields = rec.fields();
            if fields.pos < chunk.min_pos {
                continue;
            }
            // Read evidence for merging has its own filters, so it is taken
            // before the phaser decides whether to keep the read.
            if let Some(plan) = &data.merge {
                observations.observe(&fields, o.min_mapq, &plan.clips);
            }
            if !collector.add(&fields, &mut set)? {
                continue;
            }
            if let Some(dir) = shared.tmp {
                if spill.is_none() {
                    let path = dir.join(format!("region{region}.chunk{index}.bam"));
                    let mut w = BgzfWriter::create(&path, "w1")?;
                    w.write_header(sam)?;
                    spill = Some((w, path));
                }
                spill.as_mut().expect("just opened").0.write(&rec)?;
            }
        }
        let spill = match spill {
            Some((w, path)) => {
                w.close()?;
                Some(path)
            }
            None => None,
        };
        Ok(Loaded {
            set,
            spill,
            observations,
        })
    }

    fn phase(&mut self, shared: &Shared<'_>, input: PhaseInput) -> Result<Phased> {
        let o = shared.options;
        let PhaseInput {
            data,
            parts,
            observations,
        } = input;
        let mut parts = parts.into_iter();
        let mut set = parts.next().unwrap_or_default();
        for part in parts {
            set.append(part)?;
        }
        set.reads.sort_by_key(|r| r.start);

        let mut phaser = Phaser::new(&data.sites, o.max_depth);
        phaser.phase_by_htz(&mut set);
        let after_htz = HapCount::of(&phaser.haplotypes);

        let pairs = if o.pair_end {
            let result = phaser.phase_by_pair_ends(&mut set)?;
            let errors = result
                .errors
                .iter()
                .map(|&i| {
                    let r = &set.reads[i];
                    let strand = if r.reverse { '-' } else { '+' };
                    let name = String::from_utf8_lossy(set.name(r));
                    (format!("{name}{strand}"), r.start)
                })
                .collect();
            Some(PairLog {
                candidates: result.candidates,
                count: HapCount::of(&phaser.haplotypes),
                errors,
            })
        } else {
            None
        };

        // Reads are written with their values from before scaffold phasing.
        let order = if shared.tmp.is_some() {
            set.reads
                .iter()
                .map(|r| Tagged {
                    ordinal: r.ordinal,
                    hp: r.hp,
                    ht: r.ht,
                })
                .collect()
        } else {
            Vec::new()
        };

        let mut scaffold_ids = HashMap::new();
        let mut after_scaffold = None;
        if !o.vcf_scaffold.is_empty() && !set.reads.is_empty() {
            if !Path::new(&o.vcf_scaffold).exists() {
                bail!("VCF file does not exist ({})", o.vcf_scaffold);
            }
            let stop = data
                .end
                .checked_add(set.max_read_size + 1)
                .context("region end is too large")?;
            let sites = vcfio::read_scaffold(
                &o.vcf_scaffold,
                &o.sample_id,
                &data.contig,
                data.start,
                stop,
            )?;
            scaffold_ids = phaser.phase_by_scaffold(&mut set, &sites)?;
            after_scaffold = Some(HapCount::of(&phaser.haplotypes));
        }

        let edits = if shared.write_vcf || shared.merge {
            Some(vcfio::assign_phases(
                &data.variants,
                &data.sites,
                &set,
                &scaffold_ids,
            )?)
        } else {
            None
        };

        // Merging only reads the finished phasing results.
        let (merged, merge_stats) = match (&data.merge, &edits) {
            (Some(plan), Some(edits)) => mnv::merge(
                plan,
                &mnv::Input {
                    variants: &data.variants,
                    edits,
                    reads: &observations,
                    start: data.start,
                    end: data.end,
                },
                &o.mnv,
            ),
            _ => Default::default(),
        };

        Ok(Phased {
            merged,
            merge_stats,
            contig: data.contig.clone(),
            start: data.start,
            end: data.end,
            n_reads: set.reads.len(),
            n_sites: data.sites.len(),
            max_read_size: set.max_read_size,
            after_htz,
            pairs,
            after_scaffold,
            advance: phaser.haplotype_no - 1,
            haplotypes: phaser.haplotypes,
            order,
            edits,
        })
    }

    fn run(&mut self, shared: &Shared<'_>, region: usize, chunk: usize, job: Job) -> Result<Done> {
        Ok(match job {
            Job::Prepare(r) => Done::Prepared(region, Box::new(self.prepare(shared, &r)?)),
            Job::Load(data, c) => {
                Done::Loaded(region, chunk, self.load(shared, &data, c, region, chunk)?)
            }
            Job::Phase(input) => Done::Phased(region, Box::new(self.phase(shared, input)?)),
            Job::Emit {
                spills,
                order,
                offset,
            } => {
                let dir = shared.tmp.context("no temporary directory")?;
                let shards = emit_region(
                    spills,
                    &order,
                    offset,
                    dir,
                    region,
                    shared.shard_mode,
                    shared.pool,
                )?;
                Done::Emitted(region, shards)
            }
        })
    }
}

fn worker_loop(shared: &Shared<'_>, queue: &Queue, results: mpsc::Sender<Done>) {
    let mut worker = Worker::default();
    while let Some(((_, region, chunk), job)) = queue.pop() {
        let outcome = catch_unwind(AssertUnwindSafe(|| worker.run(shared, region, chunk, job)));
        let done = match outcome {
            Ok(Ok(done)) => done,
            Ok(Err(e)) => Done::Failed(e),
            Err(_) => Done::Failed(anyhow!("internal error: a worker thread panicked")),
        };
        if results.send(done).is_err() {
            break;
        }
    }
}

/// Progress of one region between preparation and commit.
#[derive(Default)]
struct InFlight {
    /// `Some(None)`: prepared, and there was nothing to do.
    prepared: Option<Option<Arc<RegionData>>>,
    records: Vec<Record>,
    loaded: Vec<Option<Loaded>>,
    missing_chunks: usize,
    spills: Vec<PathBuf>,
    phased: Option<Box<Phased>>,
}

/// Results that span regions.
pub struct Global {
    pub haplotypes: BTreeMap<u32, (Haplotype, Arc<str>)>,
    offset: u32,
}

impl Global {
    fn count(&self, local: HapCount) -> usize {
        let overlap = local.has_first && self.haplotypes.contains_key(&(self.offset + 1));
        self.haplotypes.len() + local.len - usize::from(overlap)
    }
}

struct Committer<'a> {
    options: &'a Options,
    regions: &'a [Region],
    sample: SampleSel,
    writer: Option<VcfWriter>,
    /// Output for merged variants.
    merge_writer: Option<VcfWriter>,
    merge_stats: mnv::Stats,
    log: &'a mut Logger,
    global: Global,
}

impl Committer<'_> {
    fn log_loading(&mut self, region: &Region) -> Result<()> {
        let id = &self.options.sample_id;
        let hint = if id.is_empty() {
            "<first>".to_string()
        } else {
            format!("\"{id}\"")
        };
        self.log.log(&format!(
            "Loading reads of sample {hint} for {}",
            region.name
        ))
    }

    /// Apply a region's results. Returns the haplotype offset and read order.
    fn commit(
        &mut self,
        index: usize,
        mut p: Phased,
        mut records: Vec<Record>,
        emit_reads: bool,
    ) -> Result<(u32, Vec<Tagged>)> {
        let regions = self.regions;
        let region = &regions[index];
        let offset = self.global.offset;

        self.log
            .log(&format!("Reading variants for {}", region.contig))?;
        self.log_loading(region)?;
        let (reads_htz, bases_htz) = if p.n_sites > 0 {
            (
                format!("{:.2}", p.n_reads as f64 / p.n_sites as f64),
                format!("{:.2}", (p.end - p.start + 1) as f64 / p.n_sites as f64),
            )
        } else {
            ("-".into(), "-".into())
        };
        self.log.log(&format!(
            "{} ({}:{}-{}): {} reads, {} htz sites({reads_htz} reads/htz, {bases_htz} bases/htz), \
             largest read size: {}",
            region.name, region.contig, p.start, p.end, p.n_reads, p.n_sites, p.max_read_size
        ))?;
        self.log.log("Phasing by htz")?;
        let n = self.global.count(p.after_htz);
        self.log.log(&format!("HTZ: {n} haplotypes"))?;
        if let Some(pairs) = &p.pairs {
            self.log.log("Phasing by pair-end")?;
            for (name, start) in &pairs.errors {
                self.log
                    .file_only(&format!("Pair error at {name} ({start})"))?;
            }
            self.log
                .log(&format!("Merging {} / {n}", pairs.candidates))?;
            let total = self.global.count(pairs.count);
            self.log.log(&format!(
                "Total haplotypes: {total}, Errors: {}",
                pairs.errors.len()
            ))?;
        }
        if emit_reads {
            self.log.log("Saving to BAM")?;
        }
        if let Some(count) = p.after_scaffold {
            self.log.log("Phasing by scaffold")?;
            let total = self.global.count(count);
            self.log.log(&format!("Total haplotypes: {total}"))?;
        }

        if let (Some(writer), Some(edits)) = (self.writer.as_mut(), p.edits.take()) {
            self.log.log("Saving to VCF")?;
            if edits.len() != records.len() {
                bail!("internal error: record and edit counts differ");
            }
            for (rec, edit) in records.iter_mut().zip(edits) {
                if let Some(edit) = edit {
                    let sample = self.sample.index().context("edit without a sample")?;
                    writer.set_genotype(rec, sample, &edit.genotype)?;
                    writer.set_format_int(rec, PS, sample, edit.ps.resolve(offset))?;
                    if let Some(pss) = edit.pss {
                        writer.set_format_int(rec, PSS, sample, Some(pss))?;
                    }
                }
                writer.write(rec)?;
            }
        }

        if let Some(writer) = self.merge_writer.as_mut() {
            for record in &p.merged {
                writer.write_line(&record.line(&p.contig, offset))?;
            }
            self.merge_stats.add(&p.merge_stats);
        }

        // The last haplotype of the previous region shares its number with the
        // first of this one and is replaced, as in the original.
        let contig: Arc<str> = p.contig.as_str().into();
        for (number, haplotype) in std::mem::take(&mut p.haplotypes) {
            self.global
                .haplotypes
                .insert(number + offset, (haplotype, contig.clone()));
        }
        self.global.offset = offset
            .checked_add(p.advance)
            .context("too many haplotypes")?;
        self.log.log("Region done")?;
        Ok((offset, p.order))
    }
}

struct Outputs {
    /// Sends finished shards, in region order, to the appending thread.
    shards: Option<mpsc::SyncSender<[PathBuf; 4]>>,
}

/// Schedule jobs and commit regions in order.
fn coordinate(
    committer: &mut Committer<'_>,
    queue: &Queue,
    results: &mpsc::Receiver<Done>,
    outputs: Outputs,
    window: usize,
) -> Result<()> {
    let n = committer.regions.len();
    let mut flights: BTreeMap<usize, InFlight> = BTreeMap::new();
    let mut shards: BTreeMap<usize, Option<[PathBuf; 4]>> = BTreeMap::new();
    let (mut admitted, mut committed, mut appended) = (0, 0, 0);

    while committed < n || (outputs.shards.is_some() && appended < n) {
        // Limit the regions held in memory and on disk.
        while admitted < n && admitted < committed + window && admitted < appended + 2 * window {
            flights.insert(admitted, InFlight::default());
            queue.push(
                admitted,
                0,
                Job::Prepare(committer.regions[admitted].clone()),
            );
            admitted += 1;
        }

        match results.recv().context("all worker threads stopped")? {
            Done::Failed(e) => return Err(e),
            Done::Prepared(i, prepared) => {
                let flight = flights.get_mut(&i).context("unknown region")?;
                match *prepared {
                    None => flight.prepared = Some(None),
                    Some(p) => {
                        let data = Arc::new(p.data);
                        flight.records = p.records;
                        flight.missing_chunks = p.chunks.len();
                        flight.loaded = p.chunks.iter().map(|_| None).collect();
                        flight.prepared = Some(Some(data.clone()));
                        for (c, chunk) in p.chunks.into_iter().enumerate() {
                            queue.push(i, c, Job::Load(data.clone(), chunk));
                        }
                    }
                }
            }
            Done::Loaded(i, c, loaded) => {
                let flight = flights.get_mut(&i).context("unknown region")?;
                flight.loaded[c] = Some(loaded);
                flight.missing_chunks -= 1;
                if flight.missing_chunks == 0 {
                    let mut parts = Vec::with_capacity(flight.loaded.len());
                    let mut observations = Observations::default();
                    for l in flight.loaded.drain(..) {
                        let l = l.context("missing chunk")?;
                        parts.push(l.set);
                        observations.append(l.observations);
                        flight.spills.extend(l.spill);
                    }
                    let data = flight
                        .prepared
                        .clone()
                        .flatten()
                        .context("region not prepared")?;
                    let input = PhaseInput {
                        data,
                        parts,
                        observations,
                    };
                    queue.push(i, 0, Job::Phase(input));
                }
            }
            Done::Phased(i, phased) => {
                flights.get_mut(&i).context("unknown region")?.phased = Some(phased);
            }
            Done::Emitted(i, paths) => {
                shards.insert(i, Some(paths));
            }
        }

        // Commit every region that is ready, in order.
        while let Some(flight) = flights.get(&committed) {
            let empty = matches!(flight.prepared, Some(None));
            if !empty && flight.phased.is_none() {
                break;
            }
            let flight = flights.remove(&committed).expect("present");
            match flight.phased {
                Some(p) => {
                    let emit = outputs.shards.is_some();
                    let (offset, order) = committer.commit(committed, *p, flight.records, emit)?;
                    if emit {
                        queue.push(
                            committed,
                            0,
                            Job::Emit {
                                spills: flight.spills,
                                order,
                                offset,
                            },
                        );
                    }
                }
                None => {
                    shards.insert(committed, None);
                }
            }
            committed += 1;
        }

        if let Some(sink) = &outputs.shards {
            while let Some(entry) = shards.remove(&appended) {
                if let Some(paths) = entry {
                    // A failed appender reports its own error when joined.
                    if sink.send(paths).is_err() {
                        bail!("writing the alignment output failed");
                    }
                }
                appended += 1;
            }
        } else {
            shards.clear();
            appended = committed;
        }
    }
    Ok(())
}

/// The already opened outputs of a run.
pub struct Sinks<'a> {
    pub vcf: Option<VcfWriter>,
    /// Output for merged variants.
    pub merged: Option<VcfWriter>,
    pub alignments: Option<FinalOutputs>,
    /// Required when `alignments` is set.
    pub tmp: Option<&'a TempDir>,
    pub pool: &'a Pool,
}

/// Phase all regions.
pub fn run(
    options: &Options,
    regions: &[Region],
    sample: SampleSel,
    sinks: Sinks<'_>,
    log: &mut Logger,
) -> Result<BTreeMap<u32, (Haplotype, Arc<str>)>> {
    let Sinks {
        vcf: writer,
        merged: merge_writer,
        mut alignments,
        tmp,
        pool,
    } = sinks;
    let shared = Shared {
        options,
        write_vcf: writer.is_some(),
        merge: merge_writer.is_some(),
        tmp: tmp.map(TempDir::path),
        shard_mode: alignments.as_ref().map_or("w", FinalOutputs::shard_mode),
        pool,
    };
    let queue = Queue::default();
    let mut committer = Committer {
        options,
        regions,
        sample,
        writer,
        merge_writer,
        merge_stats: mnv::Stats::default(),
        log,
        global: Global {
            haplotypes: BTreeMap::new(),
            offset: 0,
        },
    };
    let window = options.threads.max(2);

    std::thread::scope(|scope| -> Result<()> {
        let (results_tx, results_rx) = mpsc::channel();
        for _ in 0..options.threads {
            let (shared, queue, tx) = (&shared, &queue, results_tx.clone());
            scope.spawn(move || worker_loop(shared, queue, tx));
        }
        drop(results_tx);

        let (sink, appender) = match alignments.as_mut() {
            Some(files) => {
                let (tx, rx) = mpsc::sync_channel::<[PathBuf; 4]>(window);
                let handle = scope.spawn(move || -> Result<()> {
                    for paths in rx {
                        files.append(&paths)?;
                    }
                    Ok(())
                });
                (Some(tx), Some(handle))
            }
            None => (None, None),
        };

        let outcome = coordinate(
            &mut committer,
            &queue,
            &results_rx,
            Outputs { shards: sink },
            window,
        );
        queue.close();
        if let Some(handle) = appender {
            handle
                .join()
                .map_err(|_| anyhow!("the output thread panicked"))??;
        }
        outcome
    })?;

    if let Some(writer) = committer.writer.take() {
        writer.close()?;
    }
    if let Some(writer) = committer.merge_writer.take() {
        writer.close()?;
        // Appended after all phasing messages, which stay unchanged.
        for line in committer.merge_stats.summary() {
            committer.log.log(&line)?;
        }
    }
    if let Some(alignments) = alignments {
        alignments.finish()?;
    }
    Ok(committer.global.haplotypes)
}

/// Open the VCF output the way pysam chooses the format from the file name.
pub fn vcf_mode(path: &str) -> &'static str {
    if path.ends_with(".bcf") || path.ends_with(".bcf.gz") {
        "wb"
    } else if path.ends_with(".gz") {
        "wz"
    } else {
        "w"
    }
}

/// Open the first alignment handle, failing early on bad input.
pub fn check_alignment_input(o: &Options) -> Result<SamReader> {
    open_sam(o)
}

/// Thread pool for compressing the outputs.
pub fn output_pool(o: &Options) -> Result<Pool> {
    Pool::new(o.threads)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn chunks_cover_the_region() {
        let c = plan_chunks(100, 20_000_000, 50_000_000, 4);
        assert!(c.len() > 1);
        assert_eq!(c[0].start, 100);
        assert_eq!(c[0].min_pos, i64::MIN);
        assert_eq!(c.last().unwrap().end, 20_000_000);
        for w in c.windows(2) {
            assert_eq!(w[0].end, w[1].start);
            assert_eq!(w[1].min_pos, w[1].start);
        }
        // An end far beyond the contig does not create extra chunks.
        let c = plan_chunks(0, i64::MAX / 2, 3_000_000, 16);
        assert!(c.len() <= 3);
        assert_eq!(plan_chunks(5, 5, 100, 1).len(), 1);
    }
}
