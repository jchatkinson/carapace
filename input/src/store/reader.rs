//! Reads a results store from any [`StoreSource`]: frames by sample, column histories from tiles (and the untiled tail from
//! frames), stage summaries, the step table. Used by native callers and tests; PySees has its own TypeScript reader of the
//! same format.

use std::path::{Path, PathBuf};

use super::{
    crc32, Manifest, MemorySink, Precision, StoreFile, INDEX_RECORD, STEP_RECORD, STORE_VERSION,
    SUMMARY_HEADER,
};

/// Random-access reads of a store's files.
pub trait StoreSource {
    /// The file's current length (0 when it doesn't exist).
    fn len(&self, file: StoreFile) -> Result<u64, String>;
    fn read(&self, file: StoreFile, at: u64, len: usize) -> Result<Vec<u8>, String>;
}

impl StoreSource for MemorySink {
    fn len(&self, file: StoreFile) -> Result<u64, String> {
        Ok(self.files.get(&file).map_or(0, |d| d.len() as u64))
    }
    fn read(&self, file: StoreFile, at: u64, len: usize) -> Result<Vec<u8>, String> {
        let data = self
            .files
            .get(&file)
            .ok_or_else(|| format!("no {}", file.name()))?;
        let at = at as usize;
        data.get(at..at + len)
            .map(<[u8]>::to_vec)
            .ok_or_else(|| format!("{}: read past the end", file.name()))
    }
}

impl StoreSource for PathBuf {
    fn len(&self, file: StoreFile) -> Result<u64, String> {
        Ok(std::fs::metadata(self.join(file.name())).map_or(0, |m| m.len()))
    }
    fn read(&self, file: StoreFile, at: u64, len: usize) -> Result<Vec<u8>, String> {
        use std::io::{Read, Seek, SeekFrom};
        let path = self.join(file.name());
        let mut handle =
            std::fs::File::open(&path).map_err(|e| format!("{}: {e}", path.display()))?;
        handle
            .seek(SeekFrom::Start(at))
            .map_err(|e| e.to_string())?;
        let mut out = vec![0; len];
        handle
            .read_exact(&mut out)
            .map_err(|e| format!("{}: {e}", path.display()))?;
        Ok(out)
    }
}

/// A `frames.idx` record.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FrameChunk {
    pub first_sample: u32,
    pub count: u32,
    pub stage: u32,
    pub crc: u32,
    pub offset: u64,
    pub length: u64,
}

/// A `tiles.idx` record.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Tile {
    pub first_column: u32,
    pub columns: u32,
    pub first_sample: u32,
    pub count: u32,
    pub offset: u64,
    pub length: u32,
    pub crc: u32,
}

/// A `steps.dat` record: one per sample the engine produced.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StepRecord {
    pub stage: u32,
    pub flags: u32,
    pub time: f64,
    /// Its recorded sample (frame) index, or -1 when the recording interval skipped it.
    pub recorded: i32,
    pub iterations: u16,
    pub factorizations: u16,
    pub retries: u16,
    /// A recovered step's `recoveryDetail` (`super::unpack_recovery_detail`); 0 otherwise.
    pub recovery_detail: u16,
    pub elapsed: f32,
}

impl StepRecord {
    /// The verdict on the step's last failed attempt (`VerdictDetail::code`), 0 when none failed.
    pub fn verdict(&self) -> u32 {
        (self.flags & super::STEP_VERDICT_MASK) >> super::STEP_VERDICT_SHIFT
    }

    pub fn carried(&self) -> bool {
        self.flags & super::STEP_CARRIED != 0
    }
}

/// A stage's summary over every sample it produced. `argmin`/`argmax` are engine sample indices (`steps.dat` records).
#[derive(Debug, Clone, PartialEq)]
pub struct StageSummary {
    pub stage: u32,
    pub complete: bool,
    pub samples: u32,
    pub first_sample: u32,
    pub initial: Vec<f64>,
    pub last: Vec<f64>,
    pub min: Vec<f64>,
    pub max: Vec<f64>,
    pub argmin: Vec<f64>,
    pub argmax: Vec<f64>,
}

pub struct StoreReader<R: StoreSource> {
    source: R,
    pub manifest: Manifest,
    pub frames: Vec<FrameChunk>,
    pub tiles: Vec<Tile>,
}

fn u32_at(b: &[u8], at: usize) -> u32 {
    u32::from_le_bytes(b[at..at + 4].try_into().unwrap())
}
fn u64_at(b: &[u8], at: usize) -> u64 {
    u64::from_le_bytes(b[at..at + 8].try_into().unwrap())
}
fn f64_at(b: &[u8], at: usize) -> f64 {
    f64::from_le_bytes(b[at..at + 8].try_into().unwrap())
}

impl StoreReader<PathBuf> {
    pub fn open_dir(dir: impl AsRef<Path>) -> Result<Self, String> {
        StoreReader::open(dir.as_ref().to_path_buf())
    }
}

impl<R: StoreSource> StoreReader<R> {
    /// Reads the manifest and both indexes as they are now (a live store can be reopened, or [`StoreReader::refresh`]ed).
    pub fn open(source: R) -> Result<Self, String> {
        let manifest_len = source.len(StoreFile::Manifest)? as usize;
        let manifest: Manifest =
            serde_json::from_slice(&source.read(StoreFile::Manifest, 0, manifest_len)?)
                .map_err(|e| format!("manifest.json: {e}"))?;
        if manifest.store_version != STORE_VERSION {
            return Err(format!(
                "store version {} (this reader reads {STORE_VERSION})",
                manifest.store_version
            ));
        }
        let mut reader = StoreReader {
            source,
            manifest,
            frames: Vec::new(),
            tiles: Vec::new(),
        };
        reader.refresh()?;
        Ok(reader)
    }

    /// Rereads the indexes (whole records only).
    pub fn refresh(&mut self) -> Result<(), String> {
        let records = |file| -> Result<Vec<u8>, String> {
            let len = self.source.len(file)? as usize / INDEX_RECORD * INDEX_RECORD;
            if len == 0 {
                Ok(Vec::new())
            } else {
                self.source.read(file, 0, len)
            }
        };
        let frames = records(StoreFile::FramesIdx)?;
        self.frames = frames
            .chunks_exact(INDEX_RECORD)
            .map(|r| FrameChunk {
                first_sample: u32_at(r, 0),
                count: u32_at(r, 4),
                stage: u32_at(r, 8),
                crc: u32_at(r, 12),
                offset: u64_at(r, 16),
                length: u64_at(r, 24),
            })
            .collect();
        let tiles = records(StoreFile::TilesIdx)?;
        self.tiles = tiles
            .chunks_exact(INDEX_RECORD)
            .map(|r| Tile {
                first_column: u32_at(r, 0),
                columns: u32_at(r, 4),
                first_sample: u32_at(r, 8),
                count: u32_at(r, 12),
                offset: u64_at(r, 16),
                length: u32_at(r, 24),
                crc: u32_at(r, 28),
            })
            .collect();
        Ok(())
    }

    pub fn source(&self) -> &R {
        &self.source
    }

    /// Recorded samples readable now.
    pub fn recorded_samples(&self) -> u32 {
        self.frames.last().map_or(0, |f| f.first_sample + f.count)
    }

    fn decode(&self, bytes: &[u8]) -> Vec<f64> {
        match self.manifest.precision {
            Precision::F32 => bytes
                .chunks_exact(4)
                .map(|b| f64::from(f32::from_le_bytes(b.try_into().unwrap())))
                .collect(),
            Precision::F64 => bytes
                .chunks_exact(8)
                .map(|b| f64::from_le_bytes(b.try_into().unwrap()))
                .collect(),
        }
    }

    fn checked(
        &self,
        file: StoreFile,
        offset: u64,
        length: usize,
        crc: u32,
    ) -> Result<Vec<u8>, String> {
        let bytes = self.source.read(file, offset, length)?;
        if crc32(&bytes) != crc {
            return Err(format!("{}: checksum mismatch at {offset}", file.name()));
        }
        Ok(bytes)
    }

    /// The row chunk holding recorded sample `sample`.
    pub fn chunk_of(&self, sample: u32) -> Option<&FrameChunk> {
        let i = self
            .frames
            .partition_point(|f| f.first_sample + f.count <= sample);
        self.frames.get(i).filter(|f| f.first_sample <= sample)
    }

    /// Every value of a chunk, row-major.
    pub fn chunk(&self, chunk: &FrameChunk) -> Result<Vec<f64>, String> {
        Ok(self.decode(&self.checked(
            StoreFile::Frames,
            chunk.offset,
            chunk.length as usize,
            chunk.crc,
        )?))
    }

    /// One recorded sample's row (every column).
    pub fn frame(&self, sample: u32) -> Result<Vec<f64>, String> {
        let chunk = *self
            .chunk_of(sample)
            .ok_or_else(|| format!("sample {sample} not written"))?;
        let c = self.manifest.columns as usize;
        let rows = self.chunk(&chunk)?;
        let at = (sample - chunk.first_sample) as usize * c;
        Ok(rows[at..at + c].to_vec())
    }

    /// Each column's value at every recorded sample: from tiles where they exist, the rest from row chunks.
    pub fn columns(&self, columns: &[usize]) -> Result<Vec<Vec<f64>>, String> {
        let n = self.recorded_samples() as usize;
        let mut out = vec![vec![f64::NAN; n]; columns.len()];
        let mut tiled = 0;
        for tile in &self.tiles {
            let wanted: Vec<usize> = (0..columns.len())
                .filter(|&k| {
                    (tile.first_column as usize..(tile.first_column + tile.columns) as usize)
                        .contains(&columns[k])
                })
                .collect();
            tiled = tiled.max((tile.first_sample + tile.count) as usize);
            if wanted.is_empty() {
                continue;
            }
            let values = self.decode(&self.checked(
                StoreFile::Tiles,
                tile.offset,
                tile.length as usize,
                tile.crc,
            )?);
            let count = tile.count as usize;
            for k in wanted {
                let at = (columns[k] - tile.first_column as usize) * count;
                let from = tile.first_sample as usize;
                out[k][from..from + count].copy_from_slice(&values[at..at + count]);
            }
        }
        let c = self.manifest.columns as usize;
        for chunk in self
            .frames
            .iter()
            .filter(|f| (f.first_sample + f.count) as usize > tiled)
        {
            let rows = self.chunk(chunk)?;
            for r in 0..chunk.count as usize {
                let sample = chunk.first_sample as usize + r;
                for (k, &column) in columns.iter().enumerate() {
                    out[k][sample] = rows[r * c + column];
                }
            }
        }
        Ok(out)
    }

    /// The summary of every stage that has one, in stage order.
    pub fn summaries(&self) -> Result<Vec<StageSummary>, String> {
        let c = self.manifest.columns as usize;
        let block = self.manifest.summary_block_bytes();
        let available = self.source.len(StoreFile::Summary)? as usize / block;
        let mut out = Vec::new();
        for entry in &self.manifest.summaries {
            if entry.block as usize >= available {
                continue;
            }
            let b =
                self.source
                    .read(StoreFile::Summary, entry.block as u64 * block as u64, block)?;
            let array = |k: usize| {
                (0..c)
                    .map(|i| f64_at(&b, SUMMARY_HEADER + (k * c + i) * 8))
                    .collect::<Vec<_>>()
            };
            out.push(StageSummary {
                stage: u32_at(&b, 0),
                complete: u32_at(&b, 4) != 0,
                samples: u32_at(&b, 8),
                first_sample: u32_at(&b, 12),
                initial: array(0),
                last: array(1),
                min: array(2),
                max: array(3),
                argmin: array(4),
                argmax: array(5),
            });
        }
        Ok(out)
    }

    /// Every step record written so far.
    pub fn steps(&self) -> Result<Vec<StepRecord>, String> {
        let len = self.source.len(StoreFile::Steps)? as usize / STEP_RECORD * STEP_RECORD;
        if len == 0 {
            return Ok(Vec::new());
        }
        let b = self.source.read(StoreFile::Steps, 0, len)?;
        Ok(b.chunks_exact(STEP_RECORD)
            .map(|r| StepRecord {
                stage: u32_at(r, 0),
                flags: u32_at(r, 4),
                time: f64_at(r, 8),
                recorded: i32::from_le_bytes(r[16..20].try_into().unwrap()),
                iterations: u16::from_le_bytes(r[20..22].try_into().unwrap()),
                factorizations: u16::from_le_bytes(r[22..24].try_into().unwrap()),
                retries: u16::from_le_bytes(r[24..26].try_into().unwrap()),
                recovery_detail: u16::from_le_bytes(r[26..28].try_into().unwrap()),
                elapsed: f32::from_le_bytes(r[28..32].try_into().unwrap()),
            })
            .collect())
    }

    /// The failed attempts (`attempts.jsonl`), each a JSON object: `AttemptDetail` plus `stage`. A trailing partial
    /// line (a run still writing) is skipped.
    pub fn attempts(&self) -> Result<Vec<serde_json::Value>, String> {
        self.json_lines(StoreFile::Attempts)
    }

    /// The per-step events of a `high` run (`events.jsonl`): `StepEventDetail` plus `stage`.
    pub fn events(&self) -> Result<Vec<serde_json::Value>, String> {
        self.json_lines(StoreFile::Events)
    }

    fn json_lines(&self, file: StoreFile) -> Result<Vec<serde_json::Value>, String> {
        let len = self.source.len(file)? as usize;
        if len == 0 {
            return Ok(Vec::new());
        }
        let bytes = self.source.read(file, 0, len)?;
        Ok(bytes
            .split(|&b| b == b'\n')
            .filter(|line| !line.is_empty())
            .filter_map(|line| serde_json::from_slice(line).ok())
            .collect())
    }

    /// The modal results JSON, if the run wrote one.
    pub fn modal(&self) -> Result<Option<serde_json::Value>, String> {
        let len = self.source.len(StoreFile::Modal)? as usize;
        if len == 0 {
            return Ok(None);
        }
        serde_json::from_slice(&self.source.read(StoreFile::Modal, 0, len)?)
            .map(Some)
            .map_err(|e| e.to_string())
    }
}
