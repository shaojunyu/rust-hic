//! Index manifest and input fingerprints.
use anyhow::Result;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::{
    fs::{self, File},
    io::{Read, Seek, SeekFrom},
    path::Path,
    time::UNIX_EPOCH,
};

#[derive(Serialize, Deserialize)]
pub(super) struct Input {
    #[serde(default)]
    pub(super) name: String,
    #[serde(default)]
    pub(super) roles: Vec<String>,
    pub(super) path: String,
    pub(super) size: u64,
    pub(super) modified_ns: u128,
    pub(super) edge_sha256: String,
    pub(super) index: String,
    pub(super) uncompressed_size: u64,
}
#[derive(Clone, Serialize, Deserialize)]
pub(super) struct Checkpoint {
    pub(super) compressed_byte_offset: u64,
    pub(super) compressed_bits_to_prime: u8,
    pub(super) uncompressed_offset: u64,
    pub(super) has_window: bool,
}
#[derive(Clone, Serialize)]
pub(super) struct Boundary {
    pub(super) pair: Option<u64>,
    pub(super) uncompressed_offsets: Vec<u64>,
    pub(super) checkpoints: Vec<Option<Checkpoint>>,
    pub(super) read_id: String,
}

impl<'de> Deserialize<'de> for Boundary {
    fn deserialize<D: serde::Deserializer<'de>>(
        deserializer: D,
    ) -> std::result::Result<Self, D::Error> {
        #[derive(Deserialize)]
        struct Wire {
            pair: Option<u64>,
            read_id: String,
            #[serde(default)]
            uncompressed_offsets: Option<Vec<u64>>,
            #[serde(default)]
            checkpoints: Option<Vec<Option<Checkpoint>>>,
            #[serde(default)]
            r1_uncompressed_offset: Option<u64>,
            #[serde(default)]
            r2_uncompressed_offset: Option<u64>,
            #[serde(default)]
            extra_uncompressed_offsets: Vec<u64>,
            #[serde(default)]
            r1_checkpoint: Option<Checkpoint>,
            #[serde(default)]
            r2_checkpoint: Option<Checkpoint>,
            #[serde(default)]
            extra_checkpoints: Vec<Option<Checkpoint>>,
        }
        let w = Wire::deserialize(deserializer)?;
        let (offsets, checkpoints) = if let Some(offsets) = w.uncompressed_offsets {
            (
                offsets,
                w.checkpoints
                    .ok_or_else(|| serde::de::Error::missing_field("checkpoints"))?,
            )
        } else {
            let mut offsets = vec![
                w.r1_uncompressed_offset
                    .ok_or_else(|| serde::de::Error::missing_field("r1_uncompressed_offset"))?,
                w.r2_uncompressed_offset
                    .ok_or_else(|| serde::de::Error::missing_field("r2_uncompressed_offset"))?,
            ];
            offsets.extend(w.extra_uncompressed_offsets);
            let mut checkpoints = vec![w.r1_checkpoint, w.r2_checkpoint];
            checkpoints.extend(w.extra_checkpoints);
            (offsets, checkpoints)
        };
        Ok(Self {
            pair: w.pair,
            read_id: w.read_id,
            uncompressed_offsets: offsets,
            checkpoints,
        })
    }
}
#[derive(Serialize, Deserialize)]
pub(super) struct Manifest {
    pub(super) version: u32,
    pub(super) description: String,
    pub(super) inputs: Vec<Input>,
    pub(super) pairs: Option<u64>,
    pub(super) chunks: usize,
    pub(super) boundaries: Vec<Boundary>,
}

pub(super) fn fingerprint(path: &Path, index: String, uncompressed_size: u64) -> Result<Input> {
    let path = fs::canonicalize(path)?;
    let mut file = File::open(&path)?;
    let meta = file.metadata()?;
    let size = meta.len();
    let mut h = Sha256::new();
    let mut buf = vec![0; 65536];
    let n = file.read(&mut buf)?;
    h.update(&buf[..n]);
    if size > 65536 {
        file.seek(SeekFrom::Start(size - 65536))?;
        let n = file.read(&mut buf)?;
        h.update(&buf[..n]);
    }
    Ok(Input {
        name: path
            .file_name()
            .unwrap_or_default()
            .to_string_lossy()
            .into_owned(),
        roles: Vec::new(),
        path: path.to_string_lossy().into_owned(),
        size,
        modified_ns: meta.modified()?.duration_since(UNIX_EPOCH)?.as_nanos(),
        edge_sha256: h.finalize().iter().map(|b| format!("{b:02x}")).collect(),
        index,
        uncompressed_size,
    })
}

impl Boundary {
    pub(super) fn offset(&self, input: usize) -> Option<u64> {
        self.uncompressed_offsets.get(input).copied()
    }
}
impl Manifest {
    pub(super) fn validate_shape(&self) -> bool {
        let n = self.inputs.len();
        (self.version == 1 && n == 2
            || self.version == 2 && (3..=64).contains(&n)
            || self.version == 3 && (2..=64).contains(&n))
            && (1..=256).contains(&self.chunks)
            && self.boundaries.len() == self.chunks + 1
            && self
                .boundaries
                .iter()
                .all(|b| b.uncompressed_offsets.len() == n && b.checkpoints.len() == n)
            && self.inputs.iter().enumerate().all(|(i, input)| {
                self.boundaries.first().and_then(|b| b.offset(i)) == Some(0)
                    && self.boundaries.last().and_then(|b| b.offset(i))
                        == Some(input.uncompressed_size)
                    && self
                        .boundaries
                        .windows(2)
                        .all(|w| w[0].offset(i) < w[1].offset(i))
            })
    }
}
