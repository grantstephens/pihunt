//! Append-only JSONL results log.

use serde::{Deserialize, Serialize};
use std::fs::{File, OpenOptions};
use std::io::{BufRead, BufReader, Read, Write};
use std::path::Path;
use std::sync::mpsc::{Sender, channel};
use std::thread::JoinHandle;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Kind {
    Hit,
    Junk,
    Suspicious,
    Spurious,
    Excluded,
    Inconclusive,
    Skipped,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Params {
    pub base: u32,
    pub period: u32,
    pub degrees: [u32; 2],
    pub extras: Vec<String>,
    pub coeff_bound: u64,
    pub precision_digits: u32,
    pub gamma: f64,
    pub max_iterations: u64,
    pub finder: String,
    pub algo_version: u32,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DroppedRecord {
    pub column: String,
    pub relation: Vec<String>,
    pub tag: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Verify {
    pub passed: bool,
    pub residual_log10: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Record {
    pub job_id: String,
    pub batch: String,
    pub pihunt_version: String,
    pub started: String,
    pub elapsed_ms: u64,
    pub params: Params,
    pub columns: Vec<String>,
    pub dropped: Vec<DroppedRecord>,
    pub outcome: Kind,
    /// Exclusion bound reached, formatted like "1.2e5". None for skipped jobs.
    pub bound: Option<String>,
    /// How close the reduction's best candidate got to a relation (smallest `|y_i|` over the
    /// detection threshold `eps` at termination; `>= 1`, closer to 1 is nearer). None for
    /// skipped jobs or logs written before this field existed. See `Outcome::closeness`.
    #[serde(default)]
    pub closeness: Option<f64>,
    pub iterations: u64,
    /// Aligned with `columns`; present for hit/junk/suspicious/spurious.
    pub relation: Option<Vec<String>>,
    pub verify: Option<Verify>,
    /// "known" or "NEW" for hits.
    pub tag: Option<String>,
    /// Why a job was inconclusive or skipped.
    pub note: Option<String>,
    /// Job ID of the inconclusive attempt this one retries at higher precision.
    #[serde(default)]
    pub escalated_from: Option<String>,
}

/// Spawn the single writer thread. Drop the sender to finish; join to surface IO errors.
pub fn spawn_writer(
    path: &Path,
) -> std::io::Result<(Sender<Record>, JoinHandle<std::io::Result<()>>)> {
    if let Some(dir) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
        std::fs::create_dir_all(dir)?;
    }
    let mut file = OpenOptions::new()
        .create(true)
        .read(true)
        .append(true)
        .open(path)?;
    repair_tail(&mut file)?;
    let (tx, rx) = channel::<Record>();
    let handle = std::thread::spawn(move || {
        for rec in rx {
            let mut line = serde_json::to_string(&rec).expect("records always serialise");
            line.push('\n');
            // One write per record: `writeln!` would issue the newline separately.
            file.write_all(line.as_bytes())?;
        }
        Ok(())
    });
    Ok((tx, handle))
}

/// An unterminated record that is not valid JSON: what a crash mid-write leaves as the last line.
fn is_torn(line: &[u8]) -> bool {
    line.starts_with(b"{")
        && !line.ends_with(b"\n")
        && serde_json::from_slice::<serde::de::IgnoredAny>(line).is_err()
}

/// Make `file` safe to append to: a record torn by a crash is cut off, and a complete record that
/// only lost its newline gets one.
fn repair_tail(file: &mut File) -> std::io::Result<()> {
    let mut data = Vec::new();
    file.read_to_end(&mut data)?;
    let start = data.iter().rposition(|&b| b == b'\n').map_or(0, |i| i + 1);
    let tail = &data[start..];
    if tail.is_empty() {
        Ok(())
    } else if is_torn(tail) {
        file.set_len(start as u64)
    } else {
        file.write_all(b"\n")
    }
}

/// Every record in `path`. A torn last line (see [`is_torn`]) is skipped with a warning; anything
/// else malformed is an error.
pub fn read(path: &Path) -> Result<Vec<Record>, String> {
    let fail = |e: std::io::Error| format!("{}: {e}", path.display());
    let mut reader = BufReader::new(File::open(path).map_err(fail)?);
    let mut records = Vec::new();
    let mut line = Vec::new();
    for number in 1.. {
        line.clear();
        if reader.read_until(b'\n', &mut line).map_err(fail)? == 0 {
            break;
        }
        if line.iter().all(u8::is_ascii_whitespace) {
            continue;
        }
        match serde_json::from_slice(&line) {
            Ok(record) => records.push(record),
            Err(_) if is_torn(&line) => {
                eprintln!(
                    "warning: {}:{number}: skipping a partially written record",
                    path.display()
                );
            }
            Err(e) => return Err(format!("{}:{number}: {e}", path.display())),
        }
    }
    Ok(records)
}
