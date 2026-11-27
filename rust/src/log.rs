//! Timestamped messages to stderr and the log file.

use anyhow::{Context, Result};
use std::fs::File;
use std::io::Write;
use std::time::Instant;

pub struct Logger {
    path: String,
    quiet: bool,
    /// Set (and the log file created) on the first message.
    started: Option<Instant>,
    file: Option<File>,
}

impl Logger {
    pub fn new(path: &str, quiet: bool) -> Logger {
        Logger {
            path: path.to_string(),
            quiet,
            started: None,
            file: None,
        }
    }

    fn write(&mut self, text: &str, print: bool) -> Result<()> {
        if self.started.is_none() {
            if !self.path.is_empty() {
                self.file = Some(
                    File::create(&self.path)
                        .with_context(|| format!("cannot create log file {}", self.path))?,
                );
            }
            self.started = Some(Instant::now());
        }
        let secs = self
            .started
            .map_or(0.0, |s| s.elapsed().as_secs_f64())
            .round();
        let line = format!("{secs}] {text}");
        if let Some(file) = &mut self.file {
            writeln!(file, "{line}").context("cannot write the log file")?;
        }
        if print && !self.quiet {
            // A closed stderr must not stop the run.
            let _ = writeln!(std::io::stderr(), "{line}");
        }
        Ok(())
    }

    pub fn log(&mut self, text: &str) -> Result<()> {
        self.write(text, true)
    }

    pub fn file_only(&mut self, text: &str) -> Result<()> {
        self.write(text, false)
    }
}
