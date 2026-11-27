//! Phased alignment output: temporary files, per-region shards and the final
//! BAM or CRAM files.

use crate::hts::{Bam, BamStream, BgzfWriter, CramWriter, Pool, SamReader};
use anyhow::{bail, Context, Result};
use std::collections::VecDeque;
use std::fs::File;
use std::io::{Read as _, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

/// Output files in order: all reads, unphased, haplotype 1, haplotype 2.
pub const SUFFIXES: [&str; 4] = ["", "X", "1", "2"];

/// The empty BGZF block that terminates a BGZF file.
const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0x1b, 0, 0x03, 0, 0,
    0, 0, 0, 0, 0, 0, 0,
];

/// Insert `suffix` before the last dot (before the last character if there is
/// no dot).
pub fn split_name(path: &str, suffix: &str) -> String {
    let at = path
        .rfind('.')
        .or_else(|| path.char_indices().next_back().map(|(i, _)| i))
        .unwrap_or(0);
    format!("{}{suffix}{}", &path[..at], &path[at..])
}

/// A private directory for temporary files, removed when dropped.
pub struct TempDir(PathBuf);

impl TempDir {
    pub fn create(parent: &Path) -> Result<TempDir> {
        let stamp = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map_or(0, |d| d.as_nanos());
        let path = parent.join(format!(".tinkerhap-tmp-{}-{stamp}", std::process::id()));
        std::fs::create_dir(&path)
            .with_context(|| format!("cannot create temporary directory {}", path.display()))?;
        Ok(TempDir(path))
    }

    pub fn path(&self) -> &Path {
        &self.0
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// Phase result of one read, in output order.
#[derive(Debug, Clone, Copy)]
pub struct Tagged {
    /// Position of the read in the spill files.
    pub ordinal: u32,
    pub hp: u8,
    /// Local haplotype number.
    pub ht: u32,
}

/// Reads records back from a region's spill files, in file order.
struct SpillReader {
    files: std::vec::IntoIter<PathBuf>,
    current: Option<(SamReader, PathBuf)>,
}

impl SpillReader {
    fn read(&mut self, rec: &mut Bam) -> Result<()> {
        loop {
            if let Some((reader, path)) = &mut self.current {
                if reader.read(rec)? {
                    return Ok(());
                }
                let _ = std::fs::remove_file(path);
                self.current = None;
            }
            let Some(path) = self.files.next() else {
                bail!("temporary read files ended early");
            };
            let name = path.to_str().context("temporary path is not valid UTF-8")?;
            self.current = Some((SamReader::open(name, None)?, path));
        }
    }
}

/// Write one region's reads, tagged and reordered, into four header-less
/// BGZF shards.
pub fn emit_region(
    spills: Vec<PathBuf>,
    order: &[Tagged],
    offset: u32,
    dir: &Path,
    region: usize,
    level: &str,
    pool: &Pool,
) -> Result<[PathBuf; 4]> {
    let paths: [PathBuf; 4] =
        std::array::from_fn(|i| dir.join(format!("region{region}.shard{i}.bgzf")));
    let mut shards = Vec::with_capacity(4);
    for p in &paths {
        let mut shard = BgzfWriter::create(p, level)?;
        shard.use_pool(pool)?;
        shards.push(shard);
    }

    let mut spill = SpillReader {
        files: spills.into_iter(),
        current: None,
    };
    // Records read from the spill files but not yet written; `base` is the
    // ordinal of the front slot.
    let mut window: VecDeque<Option<Bam>> = VecDeque::new();
    let mut base = 0usize;
    let mut free: Vec<Bam> = Vec::new();

    for t in order {
        let at = (t.ordinal as usize)
            .checked_sub(base)
            .context("read emitted twice")?;
        while window.len() <= at {
            let mut rec = match free.pop() {
                Some(r) => r,
                None => Bam::new()?,
            };
            spill.read(&mut rec)?;
            window.push_back(Some(rec));
        }
        let mut rec = window[at].take().context("read emitted twice")?;
        while matches!(window.front(), Some(None)) {
            window.pop_front();
            base += 1;
        }

        rec.set_tag(c"HP", u32::from(t.hp))?;
        rec.set_tag(c"HT", t.ht + offset)?;
        shards[0].write(&rec)?;
        let split = match t.hp {
            1 => 2,
            2 => 3,
            _ => 1,
        };
        shards[split].write(&rec)?;
        free.push(rec);
    }
    // Remove any spill file that was read to its last record.
    if let Some((_, path)) = spill.current.take() {
        let _ = std::fs::remove_file(path);
    }
    for s in shards {
        s.close()?;
    }
    Ok(paths)
}

/// Copy a BGZF file to `out` without its end-of-file marker.
fn append_blocks(path: &Path, out: &mut File) -> Result<()> {
    let mut f = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    let len = f.metadata()?.len();
    let body = len
        .checked_sub(BGZF_EOF.len() as u64)
        .with_context(|| format!("{} is truncated", path.display()))?;
    let mut tail = [0u8; 28];
    f.seek(SeekFrom::Start(body))?;
    f.read_exact(&mut tail)?;
    if tail != BGZF_EOF {
        bail!("{} lacks the BGZF end marker", path.display());
    }
    f.seek(SeekFrom::Start(0))?;
    std::io::copy(&mut f.take(body), out)?;
    Ok(())
}

/// The four final output files. Regions are appended in order.
pub enum FinalOutputs {
    Bam(Vec<File>),
    Cram(Vec<CramWriter>),
}

impl FinalOutputs {
    pub fn is_cram_path(path: &str) -> bool {
        path.to_ascii_lowercase().ends_with(".cram")
    }

    /// Create the files and write their headers (copied from `template`).
    pub fn create(
        path: &str,
        template: &SamReader,
        reference: Option<&str>,
        pool: &Pool,
        dir: &Path,
    ) -> Result<FinalOutputs> {
        let names: Vec<String> = SUFFIXES
            .iter()
            .map(|s| {
                if s.is_empty() {
                    path.to_string()
                } else {
                    split_name(path, s)
                }
            })
            .collect();
        if Self::is_cram_path(path) {
            let writers = names
                .iter()
                .map(|n| template.cram_writer(Path::new(n), reference, Some(pool)))
                .collect::<Result<_>>()?;
            return Ok(FinalOutputs::Cram(writers));
        }

        let header = dir.join("header.bgzf");
        let mut w = BgzfWriter::create(&header, "w")?;
        w.write_header(template)?;
        w.close()?;
        let files = names
            .iter()
            .map(|n| {
                let mut f = File::create(n).with_context(|| format!("cannot create {n}"))?;
                append_blocks(&header, &mut f)?;
                Ok(f)
            })
            .collect::<Result<_>>()?;
        Ok(FinalOutputs::Bam(files))
    }

    /// Compression mode for shards that will be appended to these files.
    pub fn shard_mode(&self) -> &'static str {
        match self {
            FinalOutputs::Bam(_) => "w",
            // Shards are decoded again, so compress them lightly.
            FinalOutputs::Cram(_) => "w1",
        }
    }

    /// Append one region's shards and delete them.
    pub fn append(&mut self, shards: &[PathBuf; 4]) -> Result<()> {
        match self {
            FinalOutputs::Bam(files) => {
                for (shard, file) in shards.iter().zip(files) {
                    append_blocks(shard, file)?;
                    std::fs::remove_file(shard)?;
                }
            }
            FinalOutputs::Cram(writers) => {
                // The four files are encoded concurrently.
                std::thread::scope(|scope| {
                    let jobs: Vec<_> = shards
                        .iter()
                        .zip(writers.iter_mut())
                        .map(|(shard, writer)| scope.spawn(move || encode_cram(shard, writer)))
                        .collect();
                    jobs.into_iter()
                        .try_for_each(|j| j.join().expect("CRAM encoder panicked"))
                })?;
            }
        }
        Ok(())
    }

    /// Terminate and close the files.
    pub fn finish(self) -> Result<()> {
        match self {
            FinalOutputs::Bam(files) => {
                for mut f in files {
                    f.write_all(&BGZF_EOF)?;
                    f.flush()?;
                }
            }
            FinalOutputs::Cram(writers) => {
                for w in writers {
                    w.close()?;
                }
            }
        }
        Ok(())
    }
}

fn encode_cram(shard: &Path, writer: &mut CramWriter) -> Result<()> {
    // A shard is raw BAM data without a header: read it as records only.
    let mut reader = BamStream::open(shard)?;
    let mut rec = Bam::new()?;
    while reader.read(&mut rec)? {
        writer.write(&rec)?;
    }
    drop(reader);
    std::fs::remove_file(shard)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn split_names() {
        assert_eq!(split_name("a/b.bam", "1"), "a/b1.bam");
        assert_eq!(split_name("a.d/out", "X"), "aX.d/out");
        assert_eq!(split_name("out", "2"), "ou2t");
    }
}
