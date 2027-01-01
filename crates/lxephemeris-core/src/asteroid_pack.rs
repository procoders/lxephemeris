//! Compact, disk-backed ephemeris pack for very large minor-planet catalogues (`.lxap`).
//!
//! A `.bsp` kernel stores full `f64` Chebyshev coefficients and is read into memory whole, which
//! does not scale from 68 bodies to tens of thousands. A pack instead stores heliocentric
//! Chebyshev coefficients quantised to a fixed *geocentric angular* tolerance on an adaptive
//! dyadic time grid. Only the index lives in memory; one body's block (tens of KB) is read from
//! disk on demand and kept in a small LRU cache.
//!
//! All integers are little-endian. Layout:
//!
//! ```text
//! header (64 B)  magic[8] version:u32 count:u32 center:i32 frame:i32
//!                start_et:f64 end_et:f64 tolerance_arcsec:f64 root_spans:u32 reserved[4]
//!                index_sha256_prefix[8]
//! index          count x { mpc:u32 len:u32 offset:u64 block_sha256_prefix[8] }, sorted by mpc
//! block          segment_count:u16, then per segment:
//!                level:u8 degree:u8 quantum_exp:i8, (degree+1) x width:6 bit,
//!                3 axes x (degree+1) signed coefficients of `width` bits, padded to a byte
//! ```
//!
//! A segment at `level` spans `(end_et - start_et) / root_spans / 2^level` seconds; segments are
//! contiguous, so their start times are implied by the order.

use crate::daf::eval_chebyshev_1d;
use crate::error::EphemerisError;
use crate::spk::TargetCoverage;
use crate::types::{MpcNumber, JD_J2000, SECONDS_PER_DAY};
use sha2::{Digest as _, Sha256};
use std::collections::HashMap;
use std::fs::File;
use std::io::{Read as _, Seek as _, SeekFrom};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, PoisonError};

/// File name [`crate::Engine::from_data_dir`] looks for next to the `.bsp` kernels.
pub const ASTEROID_PACK_FILENAME: &str = "asteroids_named_1850_2100.lxap";

const MAGIC: &[u8; 8] = b"LXAPACK\0";
const VERSION: u32 = 1;
const HEADER_LEN: usize = 64;
const ENTRY_LEN: usize = 24;
const WIDTH_BITS: u32 = 6;
const MAX_DEGREE: usize = 40;
const MAX_LEVEL: u8 = 20;
const CACHED_BODIES: usize = 24;

type Vec3 = [f64; 3];

fn checksum8(bytes: &[u8]) -> [u8; 8] {
    let digest = Sha256::digest(bytes);
    let mut out = [0_u8; 8];
    for (slot, byte) in out.iter_mut().zip(digest.iter()) {
        *slot = *byte;
    }
    out
}

fn take<const N: usize>(bytes: &[u8], at: usize) -> Option<[u8; N]> {
    bytes.get(at..at.checked_add(N)?)?.try_into().ok()
}

struct BitReader<'a> {
    bytes: &'a [u8],
    bit: usize,
}

impl BitReader<'_> {
    fn read(&mut self, width: u32) -> Option<u64> {
        let mut out = 0_u64;
        let mut got = 0_u32;
        while got < width {
            let byte = u64::from(*self.bytes.get(self.bit / 8)?);
            let offset = (self.bit % 8) as u32;
            let n = (8 - offset).min(width - got);
            out |= ((byte >> offset) & ((1 << n) - 1)) << got;
            got += n;
            self.bit += n as usize;
        }
        Some(out)
    }

    fn read_signed(&mut self, width: u32) -> Option<i64> {
        if width == 0 {
            return Some(0);
        }
        let shift = 64 - width;
        Some(((self.read(width)? << shift) as i64) >> shift)
    }
}

struct Segment {
    start_et_s: f64,
    span_s: f64,
    degree: usize,
    quantum_km: f64,
    /// Byte offset of this segment's width table inside the block.
    offset: usize,
}

struct Block {
    bytes: Vec<u8>,
    segments: Vec<Segment>,
}

impl Block {
    fn parse(bytes: Vec<u8>, start_et_s: f64, root_span_s: f64) -> Option<Self> {
        let count = usize::from(u16::from_le_bytes(take(&bytes, 0)?));
        let mut segments = Vec::with_capacity(count);
        let mut at = 2_usize;
        let mut units = 0_u64;
        let unit_s = root_span_s / f64::from(1_u32 << MAX_LEVEL);
        for _ in 0..count {
            let [level, degree, exp] = take::<3>(&bytes, at)?;
            if level > MAX_LEVEL || usize::from(degree) > MAX_DEGREE {
                return None;
            }
            let degree = usize::from(degree);
            let offset = at + 3;
            let mut reader = BitReader {
                bytes: bytes.get(offset..)?,
                bit: 0,
            };
            let mut bits = (degree + 1) * WIDTH_BITS as usize;
            for _ in 0..=degree {
                bits += 3 * usize::try_from(reader.read(WIDTH_BITS)?).ok()?;
            }
            let span_units = 1_u64 << (MAX_LEVEL - level);
            segments.push(Segment {
                start_et_s: start_et_s + units as f64 * unit_s,
                span_s: span_units as f64 * unit_s,
                degree,
                quantum_km: f64::from(i8::from_le_bytes([exp])).exp2(),
                offset,
            });
            units += span_units;
            at = offset + bits.div_ceil(8);
        }
        (count > 0 && at == bytes.len()).then_some(Self { bytes, segments })
    }

    fn eval(&self, et_s: f64) -> Option<(Vec3, Vec3)> {
        let idx = self
            .segments
            .partition_point(|s| s.start_et_s <= et_s)
            .saturating_sub(1);
        let seg = self.segments.get(idx)?;
        let radius = 0.5 * seg.span_s;
        let tau = ((et_s - seg.start_et_s - radius) / radius).clamp(-1.0, 1.0);
        let mut reader = BitReader {
            bytes: self.bytes.get(seg.offset..)?,
            bit: 0,
        };
        let mut widths = [0_u32; MAX_DEGREE + 1];
        for slot in widths.iter_mut().take(seg.degree + 1) {
            *slot = reader.read(WIDTH_BITS)? as u32;
        }
        let mut pos = [0.0; 3];
        let mut vel = [0.0; 3];
        for (p, v) in pos.iter_mut().zip(vel.iter_mut()) {
            let mut coeffs = [0.0_f64; MAX_DEGREE + 1];
            for (c, width) in coeffs.iter_mut().zip(widths).take(seg.degree + 1) {
                *c = reader.read_signed(width)? as f64 * seg.quantum_km;
            }
            (*p, *v) = eval_chebyshev_1d(coeffs.get(..=seg.degree)?, tau, radius);
        }
        Some((pos, vel))
    }
}

struct Entry {
    len: u32,
    offset: u64,
    checksum: [u8; 8],
}

#[derive(Default)]
struct BlockCache {
    blocks: HashMap<i32, (Arc<Block>, u64)>,
    tick: u64,
}

/// Read-only handle to a `.lxap` pack: index in memory, body blocks on disk.
pub struct AsteroidPack {
    path: PathBuf,
    file: Mutex<File>,
    center_id: i32,
    start_et_s: f64,
    end_et_s: f64,
    root_span_s: f64,
    tolerance_arcsec: f64,
    coverage: Vec<TargetCoverage>,
    entries: Vec<Entry>,
    cache: Mutex<BlockCache>,
}

fn read_at(file: &Mutex<File>, buf: &mut [u8], offset: u64) -> std::io::Result<()> {
    let mut handle = file.lock().unwrap_or_else(PoisonError::into_inner);
    handle.seek(SeekFrom::Start(offset))?;
    handle.read_exact(buf)
}

impl AsteroidPack {
    /// Opens a pack, reading and verifying only its header and index.
    pub fn open(path: impl AsRef<Path>) -> Result<Self, EphemerisError> {
        let path = path.as_ref().to_path_buf();
        let corrupt = |reason: &str| EphemerisError::CorruptKernel {
            path: path.display().to_string(),
            reason: reason.to_owned(),
        };
        let missing = |e: std::io::Error| EphemerisError::MissingData {
            detail: format!("Failed to read asteroid pack '{}': {e}", path.display()),
        };

        let mut file = File::open(&path).map_err(missing)?;
        let file_len = file.metadata().map_err(missing)?.len();
        let mut header = [0_u8; HEADER_LEN];
        file.read_exact(&mut header)
            .map_err(|_| corrupt("Truncated header"))?;
        if !header.starts_with(MAGIC) {
            return Err(corrupt("Not an asteroid pack"));
        }
        let u32_at = |at| take(&header, at).map_or(0, u32::from_le_bytes);
        let i32_at = |at| take(&header, at).map_or(0, i32::from_le_bytes);
        let f64_at = |at| take(&header, at).map_or(f64::NAN, f64::from_le_bytes);
        if u32_at(8) != VERSION {
            return Err(corrupt("Unsupported pack version"));
        }
        let count = u32_at(12) as usize;
        let (center_id, frame_id) = (i32_at(16), i32_at(20));
        let (start_et_s, end_et_s, tolerance_arcsec) = (f64_at(24), f64_at(32), f64_at(40));
        let root_spans = u32_at(48);
        let span = end_et_s - start_et_s;
        if !span.is_finite() || span <= 0.0 || root_spans == 0 {
            return Err(corrupt("Invalid time range"));
        }

        let index_len = count * ENTRY_LEN;
        if (HEADER_LEN + index_len) as u64 > file_len {
            return Err(corrupt("Truncated index"));
        }
        let mut index = vec![0_u8; index_len];
        file.read_exact(&mut index)
            .map_err(|_| corrupt("Truncated index"))?;
        if take::<8>(&header, 56) != Some(checksum8(&index)) {
            return Err(corrupt("Index checksum mismatch"));
        }

        let mut entries = Vec::with_capacity(count);
        let mut coverage: Vec<TargetCoverage> = Vec::with_capacity(count);
        for raw in index.chunks_exact(ENTRY_LEN) {
            let mpc = take(raw, 0).map_or(0, u32::from_le_bytes);
            let entry = Entry {
                len: take(raw, 4).map_or(0, u32::from_le_bytes),
                offset: take(raw, 8).map_or(u64::MAX, u64::from_le_bytes),
                checksum: take(raw, 16).unwrap_or_default(),
            };
            let target_id = MpcNumber(mpc).standard_naif_spk_id();
            if coverage.last().is_some_and(|c| c.target_id >= target_id) {
                return Err(corrupt("Index is not sorted by MPC number"));
            }
            if entry.offset.saturating_add(u64::from(entry.len)) > file_len {
                return Err(corrupt("Body block lies outside the file"));
            }
            entries.push(entry);
            coverage.push(TargetCoverage {
                target_id,
                center_id,
                frame_id,
                spk_type: 2,
                start_jd_tdb: JD_J2000 + start_et_s / SECONDS_PER_DAY,
                end_jd_tdb: JD_J2000 + end_et_s / SECONDS_PER_DAY,
                segment_count: 1,
                has_gaps: false,
                has_overlaps: false,
            });
        }

        Ok(Self {
            file: Mutex::new(file),
            center_id,
            start_et_s,
            end_et_s,
            root_span_s: span / f64::from(root_spans),
            tolerance_arcsec,
            coverage,
            entries,
            cache: Mutex::default(),
            path,
        })
    }

    /// Number of bodies in the pack.
    #[must_use]
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Geocentric angular tolerance the pack was built to, in arcseconds.
    #[must_use]
    pub const fn tolerance_arcsec(&self) -> f64 {
        self.tolerance_arcsec
    }

    /// NAIF ID of the body every packed position is relative to.
    #[must_use]
    pub const fn center_id(&self) -> i32 {
        self.center_id
    }

    fn position(&self, target_id: i32) -> Option<usize> {
        self.coverage
            .binary_search_by_key(&target_id, |c| c.target_id)
            .ok()
    }

    /// Coverage of `target_id`, or `None` if the pack does not contain it.
    #[must_use]
    pub fn coverage(&self, target_id: i32) -> Option<&TargetCoverage> {
        self.coverage.get(self.position(target_id)?)
    }

    fn block(&self, target_id: i32) -> Result<Arc<Block>, EphemerisError> {
        {
            let mut cache = self.cache.lock().unwrap_or_else(PoisonError::into_inner);
            cache.tick += 1;
            let tick = cache.tick;
            if let Some((block, used)) = cache.blocks.get_mut(&target_id) {
                *used = tick;
                return Ok(Arc::clone(block));
            }
        }

        let corrupt = |reason: String| EphemerisError::CorruptKernel {
            path: self.path.display().to_string(),
            reason: format!("NAIF:{target_id}: {reason}"),
        };
        let entry = self
            .position(target_id)
            .and_then(|idx| self.entries.get(idx))
            .ok_or_else(|| EphemerisError::UnsupportedBody {
                body: format!("NAIF:{target_id}"),
            })?;
        let mut bytes = vec![0_u8; entry.len as usize];
        read_at(&self.file, &mut bytes, entry.offset)
            .map_err(|e| corrupt(format!("block read failed: {e}")))?;
        if checksum8(&bytes) != entry.checksum {
            return Err(corrupt("block checksum mismatch".to_owned()));
        }
        let block = Block::parse(bytes, self.start_et_s, self.root_span_s)
            .map(Arc::new)
            .ok_or_else(|| corrupt("malformed block".to_owned()))?;

        let mut cache = self.cache.lock().unwrap_or_else(PoisonError::into_inner);
        if cache.blocks.len() >= CACHED_BODIES {
            let oldest = cache.blocks.iter().min_by_key(|(_, (_, used))| *used);
            if let Some(id) = oldest.map(|(id, _)| *id) {
                cache.blocks.remove(&id);
            }
        }
        let tick = cache.tick;
        cache.blocks.insert(target_id, (Arc::clone(&block), tick));
        Ok(block)
    }

    /// Position (km) and velocity (km/s) of `target_id` relative to [`Self::center_id`], ICRF.
    pub fn state_km(&self, target_id: i32, et_s: f64) -> Result<(Vec3, Vec3), EphemerisError> {
        let block = self.block(target_id)?;
        if !(self.start_et_s..=self.end_et_s).contains(&et_s) {
            return Err(EphemerisError::OutOfCoverage {
                body: format!("NAIF:{target_id}"),
                epoch_jd_tdb: JD_J2000 + et_s / SECONDS_PER_DAY,
                start_jd_tdb: JD_J2000 + self.start_et_s / SECONDS_PER_DAY,
                end_jd_tdb: JD_J2000 + self.end_et_s / SECONDS_PER_DAY,
            });
        }
        block
            .eval(et_s)
            .ok_or_else(|| EphemerisError::CorruptKernel {
                path: self.path.display().to_string(),
                reason: format!("NAIF:{target_id}: malformed segment"),
            })
    }
}

pub use build::{build_asteroid_pack, encode_body, PackSpec};

/// Offline encoder. Indexing is over fixed-size, locally constructed tables.
#[allow(clippy::indexing_slicing)]
mod build {
    use super::{
        checksum8, EphemerisError, MAGIC, MAX_DEGREE, MAX_LEVEL, VERSION, WIDTH_BITS, HEADER_LEN,
        ENTRY_LEN, Vec3,
    };
    use crate::types::SECONDS_PER_DAY;
    use std::f64::consts::PI;

    const NODES: usize = 48;
    const CHECKS: usize = 161;
    const ARCSEC_RAD: f64 = PI / 648_000.0;
    /// Distances below this are not resolved further (an observer stands on the surface anyway).
    const MIN_DISTANCE_KM: f64 = 6_378.0;
    /// Splitting a segment that already fits within this degree almost never pays off.
    const GOOD_DEGREE: usize = 18;
    /// Segments shorter than this are only tried when a longer one cannot meet the tolerance.
    const SPLIT_FLOOR_S: f64 = 40.0 * SECONDS_PER_DAY;

    /// JPL trajectories can jump by a few km at an integrator restart near a flyby. No polynomial
    /// follows a jump, so segments this short accept the smallest looser tolerance that fits.
    const JUMP_SPAN_S: f64 = 900.0;
    const MAX_LOOSENING: f64 = 1024.0;

    /// Parameters shared by every body of a pack.
    #[derive(Debug, Clone, Copy)]
    pub struct PackSpec {
        pub center_id: i32,
        pub frame_id: i32,
        pub start_et_s: f64,
        pub end_et_s: f64,
        pub tolerance_arcsec: f64,
        /// Number of equal top-level intervals the time range is divided into.
        pub root_spans: u32,
    }

    type Coeffs = [[f64; NODES]; 3];

    struct Candidate {
        bits: u32,
        degree: usize,
        exp: i32,
        widths: [u32; NODES],
        quantised: [[i64; NODES]; 3],
    }

    struct Encoded {
        bytes: Vec<u8>,
        segments: usize,
    }

    #[derive(Default)]
    struct BitWriter {
        bytes: Vec<u8>,
        bit: usize,
    }

    impl BitWriter {
        fn write(&mut self, value: u64, width: u32) {
            for i in 0..width {
                if self.bit % 8 == 0 {
                    self.bytes.push(0);
                }
                let last = self.bytes.len() - 1;
                self.bytes[last] |= (((value >> i) & 1) as u8) << (self.bit % 8);
                self.bit += 1;
            }
        }
    }

    /// Per-day lower bounds of the Earth-body distance, so a fast flyby between samples still
    /// tightens the tolerance of the segment that contains it.
    struct Distances {
        start_et_s: f64,
        step_s: f64,
        min_km: Vec<f64>,
    }

    impl Distances {
        fn min_over(&self, t0: f64, t1: f64) -> f64 {
            let last = self.min_km.len() - 1;
            let idx = |t: f64| (((t - self.start_et_s) / self.step_s).round().max(0.0)) as usize;
            self.min_km[idx(t0).min(last)..=idx(t1).min(last)]
                .iter()
                .copied()
                .fold(f64::INFINITY, f64::min)
        }
    }

    struct Encoder<'a, F> {
        spec: &'a PackSpec,
        state: F,
        distances: Distances,
        /// `cos(j * angle_k)` for the sampling nodes.
        nodes: Vec<[f64; NODES]>,
        /// `T_j(tau)` on a uniform check grid.
        checks: Vec<[f64; NODES]>,
    }

    fn signed_width(max_abs: i64) -> u32 {
        if max_abs == 0 {
            0
        } else {
            65 - max_abs.leading_zeros()
        }
    }

    impl<F> Encoder<'_, F>
    where
        F: Fn(f64) -> Result<(Vec3, Vec3), EphemerisError>,
    {
        fn fit(&self, t0: f64, span: f64) -> Result<Coeffs, EphemerisError> {
            let radius = 0.5 * span;
            let mut coeffs = [[0.0; NODES]; 3];
            for row in &self.nodes {
                let t = (t0 + radius + radius * row[1]).clamp(self.spec.start_et_s, self.spec.end_et_s);
                let (pos, _) = (self.state)(t)?;
                for axis in 0..3 {
                    for j in 0..NODES {
                        let scale = if j == 0 { 1.0 } else { 2.0 } / NODES as f64;
                        coeffs[axis][j] += scale * pos[axis] * row[j];
                    }
                }
            }
            Ok(coeffs)
        }

        /// Largest position error of the truncated, quantised series against the full one.
        fn error_km(&self, coeffs: &Coeffs, quantised: &[[i64; NODES]; 3], quantum: f64) -> f64 {
            let mut diff = [[0.0; NODES]; 3];
            for axis in 0..3 {
                for j in 0..NODES {
                    diff[axis][j] = coeffs[axis][j] - quantised[axis][j] as f64 * quantum;
                }
            }
            let mut worst = 0.0_f64;
            for basis in &self.checks {
                let mut sq = 0.0;
                for d in &diff {
                    let e: f64 = d.iter().zip(basis).map(|(c, t)| c * t).sum();
                    sq += e * e;
                }
                worst = worst.max(sq);
            }
            worst.sqrt()
        }

        /// Cheapest encoding of one segment that meets the tolerance, with its degree.
        fn encode_single(
            &self,
            level: u8,
            t0: f64,
            span: f64,
            loosening: f64,
        ) -> Result<Option<(Encoded, usize)>, EphemerisError> {
            let distance = self.distances.min_over(t0, t0 + span).max(MIN_DISTANCE_KM);
            let tol = loosening * self.spec.tolerance_arcsec * ARCSEC_RAD * distance;
            let coeffs = self.fit(t0, span)?;
            let norm = |j: usize| (0..3).map(|a| coeffs[a][j].powi(2)).sum::<f64>().sqrt();
            let aliased: f64 = (NODES - 4..NODES).map(norm).sum();
            if aliased > 0.02 * tol {
                return Ok(None);
            }

            let mut best: Option<Candidate> = None;
            let top = tol.log2().floor() as i32 + 1;
            for exp in (top - 4..=top).rev() {
                let quantum = f64::from(exp).exp2();
                let mut q = [[0_i64; NODES]; 3];
                let mut accepted = None;
                for degree in 0..=MAX_DEGREE {
                    for axis in 0..3 {
                        q[axis][degree] = (coeffs[axis][degree] / quantum).round() as i64;
                    }
                    let tail = (degree + 1..NODES).map(norm).fold(0.0, f64::max);
                    if tail <= tol && self.error_km(&coeffs, &q, quantum) <= tol {
                        accepted = Some(degree);
                        break;
                    }
                }
                let Some(degree) = accepted else { continue };
                let mut widths = [0_u32; NODES];
                let mut bits = 24;
                for (j, width) in widths.iter_mut().enumerate().take(degree + 1) {
                    *width = (0..3).map(|a| signed_width(q[a][j].abs())).max().unwrap_or(0);
                    bits += WIDTH_BITS + 3 * *width;
                }
                if best.as_ref().map_or(true, |b| bits < b.bits) {
                    best = Some(Candidate {
                        bits,
                        degree,
                        exp,
                        widths,
                        quantised: q,
                    });
                }
            }

            let Some(Candidate {
                degree,
                exp,
                widths,
                quantised: q,
                ..
            }) = best
            else {
                return Ok(None);
            };
            let Ok(exp) = i8::try_from(exp) else {
                return Ok(None);
            };
            let mut writer = BitWriter::default();
            writer.write(u64::from(level), 8);
            writer.write(degree as u64, 8);
            writer.write(u64::from(exp.to_le_bytes()[0]), 8);
            for width in &widths[..=degree] {
                writer.write(u64::from(*width), WIDTH_BITS);
            }
            for axis in &q {
                for j in 0..=degree {
                    writer.write(axis[j] as u64, widths[j]);
                }
            }
            Ok(Some((
                Encoded {
                    bytes: writer.bytes,
                    segments: 1,
                },
                degree,
            )))
        }

        fn encode_node(&self, level: u8, t0: f64, span: f64) -> Result<Encoded, EphemerisError> {
            let single = self.encode_single(level, t0, span, 1.0)?;
            let try_split = match &single {
                None => true,
                Some((_, degree)) => *degree > GOOD_DEGREE && span > SPLIT_FLOOR_S,
            };
            if !try_split {
                if let Some((encoded, _)) = single {
                    return Ok(encoded);
                }
            }
            if level >= MAX_LEVEL || span < JUMP_SPAN_S {
                let mut loosening = 2.0;
                while loosening <= MAX_LOOSENING {
                    if let Some((encoded, _)) = self.encode_single(level, t0, span, loosening)? {
                        return Ok(encoded);
                    }
                    loosening *= 2.0;
                }
                return Err(EphemerisError::NonConvergence {
                    solver: "AsteroidPackFit".to_owned(),
                    iterations: u32::from(level),
                    residual: span,
                });
            }
            let half = 0.5 * span;
            let mut split = self.encode_node(level + 1, t0, half)?;
            let right = self.encode_node(level + 1, t0 + half, half)?;
            split.bytes.extend(right.bytes);
            split.segments += right.segments;
            Ok(match single {
                Some((encoded, _)) if encoded.bytes.len() <= split.bytes.len() => encoded,
                _ => split,
            })
        }
    }

    /// Encodes one body. `state` returns `(pos_km, vel_km_s)` relative to the pack center and
    /// `earth` the Earth's position in the same frame, both at ET seconds past J2000.
    pub fn encode_body<F, E>(spec: &PackSpec, state: F, earth: E) -> Result<Vec<u8>, EphemerisError>
    where
        F: Fn(f64) -> Result<(Vec3, Vec3), EphemerisError>,
        E: Fn(f64) -> Result<(Vec3, Vec3), EphemerisError>,
    {
        let range = spec.end_et_s - spec.start_et_s;
        let steps = (range / SECONDS_PER_DAY).ceil().max(1.0) as usize;
        let step_s = range / steps as f64;
        let mut min_km = Vec::with_capacity(steps + 1);
        for i in 0..=steps {
            let t = (spec.start_et_s + i as f64 * step_s).min(spec.end_et_s);
            let ((p, v), (pe, ve)) = (state(t)?, earth(t)?);
            let r: Vec3 = std::array::from_fn(|a| p[a] - pe[a]);
            let u: Vec3 = std::array::from_fn(|a| v[a] - ve[a]);
            let speed_sq: f64 = u.iter().map(|x| x * x).sum();
            let dot: f64 = r.iter().zip(&u).map(|(a, b)| a * b).sum();
            let dt = (-dot / speed_sq.max(1e-12)).clamp(-0.5 * step_s, 0.5 * step_s);
            let near: f64 = (0..3).map(|a| (r[a] + u[a] * dt).powi(2)).sum();
            min_km.push(0.9 * near.sqrt());
        }

        let encoder = Encoder {
            spec,
            state,
            distances: Distances {
                start_et_s: spec.start_et_s,
                step_s,
                min_km,
            },
            nodes: (0..NODES)
                .map(|k| {
                    let angle = PI * (k as f64 + 0.5) / NODES as f64;
                    std::array::from_fn(|j| (j as f64 * angle).cos())
                })
                .collect(),
            checks: (0..CHECKS)
                .map(|k| {
                    let angle = PI * k as f64 / (CHECKS - 1) as f64;
                    std::array::from_fn(|j| (j as f64 * angle).cos())
                })
                .collect(),
        };

        let root_span = range / f64::from(spec.root_spans);
        let mut body = Encoded {
            bytes: Vec::new(),
            segments: 0,
        };
        for i in 0..spec.root_spans {
            let node = encoder.encode_node(0, spec.start_et_s + f64::from(i) * root_span, root_span)?;
            body.bytes.extend(node.bytes);
            body.segments += node.segments;
        }
        let count = u16::try_from(body.segments).map_err(|_| EphemerisError::InvalidInput {
            message: format!("Body needs {} segments, more than a block can hold", body.segments),
        })?;
        let mut block = count.to_le_bytes().to_vec();
        block.extend(body.bytes);
        Ok(block)
    }

    /// Assembles encoded body blocks into a complete pack file.
    pub fn build_asteroid_pack(
        spec: &PackSpec,
        mut bodies: Vec<(u32, Vec<u8>)>,
    ) -> Result<Vec<u8>, EphemerisError> {
        bodies.sort_by_key(|(mpc, _)| *mpc);
        let too_large = |_| EphemerisError::InvalidInput {
            message: "Asteroid pack exceeds format limits".to_owned(),
        };
        let mut offset = HEADER_LEN + bodies.len() * ENTRY_LEN;
        let mut index = Vec::with_capacity(bodies.len() * ENTRY_LEN);
        for (mpc, block) in &bodies {
            index.extend(mpc.to_le_bytes());
            index.extend(u32::try_from(block.len()).map_err(too_large)?.to_le_bytes());
            index.extend((offset as u64).to_le_bytes());
            index.extend(checksum8(block));
            offset += block.len();
        }

        let mut out = Vec::with_capacity(offset);
        out.extend(MAGIC);
        out.extend(VERSION.to_le_bytes());
        out.extend(u32::try_from(bodies.len()).map_err(too_large)?.to_le_bytes());
        out.extend(spec.center_id.to_le_bytes());
        out.extend(spec.frame_id.to_le_bytes());
        out.extend(spec.start_et_s.to_le_bytes());
        out.extend(spec.end_et_s.to_le_bytes());
        out.extend(spec.tolerance_arcsec.to_le_bytes());
        out.extend(spec.root_spans.to_le_bytes());
        out.extend([0_u8; 4]);
        out.extend(checksum8(&index));
        out.extend(index);
        for (_, block) in bodies {
            out.extend(block);
        }
        Ok(out)
    }
}

#[cfg(test)]
#[allow(clippy::indexing_slicing)]
mod tests {
    use super::*;

    const YEAR_S: f64 = 365.25 * SECONDS_PER_DAY;

    fn circular(radius_km: f64, period_s: f64) -> impl Fn(f64) -> Result<(Vec3, Vec3), EphemerisError> {
        move |t| {
            let w = std::f64::consts::TAU / period_s;
            let (s, c) = (w * t).sin_cos();
            Ok((
                [radius_km * c, radius_km * s, 0.1 * radius_km * s],
                [-radius_km * w * s, radius_km * w * c, 0.1 * radius_km * w * c],
            ))
        }
    }

    fn sample_pack() -> Vec<u8> {
        let spec = PackSpec {
            center_id: 10,
            frame_id: 1,
            start_et_s: -5.0 * YEAR_S,
            end_et_s: 5.0 * YEAR_S,
            tolerance_arcsec: 0.05,
            root_spans: 4,
        };
        let earth = circular(1.496e8, YEAR_S);
        let far = encode_body(&spec, circular(4.1e8, 4.6 * YEAR_S), &earth).expect("far body");
        let near = encode_body(&spec, circular(1.7e8, 1.2 * YEAR_S), &earth).expect("near body");
        build_asteroid_pack(&spec, vec![(7726, far), (433, near)]).expect("pack")
    }

    fn write_temp(tag: &str, bytes: &[u8]) -> PathBuf {
        let path = std::env::temp_dir().join(format!("lxap_{tag}_{}.lxap", std::process::id()));
        std::fs::write(&path, bytes).expect("write pack");
        path
    }

    #[test]
    fn round_trip_stays_within_angular_tolerance() {
        let path = write_temp("round_trip", &sample_pack());
        let pack = AsteroidPack::open(&path).expect("open");
        assert_eq!(pack.len(), 2);
        let earth = circular(1.496e8, YEAR_S);
        for (id, truth) in [
            (20_007_726, circular(4.1e8, 4.6 * YEAR_S)),
            (20_000_433, circular(1.7e8, 1.2 * YEAR_S)),
        ] {
            for i in 0..=4000 {
                let t = (-5.0 + 10.0 * f64::from(i) / 4000.0) * YEAR_S;
                let (got, _) = pack.state_km(id, t).expect("state");
                let ((want, _), (obs, _)) = (truth(t).expect("truth"), earth(t).expect("earth"));
                let err: f64 = (0..3).map(|a| (got[a] - want[a]).powi(2)).sum::<f64>().sqrt();
                let dist: f64 = (0..3).map(|a| (want[a] - obs[a]).powi(2)).sum::<f64>().sqrt();
                let arcsec = (err / dist).to_degrees() * 3600.0;
                assert!(arcsec <= 0.0501, "NAIF {id} at {t}: {arcsec} arcsec");
            }
        }
        std::fs::remove_file(path).ok();
    }

    #[test]
    fn unknown_body_and_out_of_range_epoch_are_distinct_errors() {
        let path = write_temp("errors", &sample_pack());
        let pack = AsteroidPack::open(&path).expect("open");
        assert!(pack.coverage(20_000_001).is_none());
        assert!(matches!(
            pack.state_km(20_000_001, 0.0),
            Err(EphemerisError::UnsupportedBody { .. })
        ));
        assert!(matches!(
            pack.state_km(20_000_433, 6.0 * YEAR_S),
            Err(EphemerisError::OutOfCoverage { .. })
        ));
        std::fs::remove_file(path).ok();
    }

    #[test]
    fn damaged_files_are_rejected() {
        let good = sample_pack();
        for (tag, at) in [("magic", 0), ("index", HEADER_LEN + 1)] {
            let mut bad = good.clone();
            bad[at] ^= 0xFF;
            let path = write_temp(tag, &bad);
            assert!(AsteroidPack::open(&path).is_err(), "{tag}");
            std::fs::remove_file(path).ok();
        }
        let path = write_temp("truncated", &good[..good.len() - 10]);
        assert!(AsteroidPack::open(&path).is_err());
        std::fs::remove_file(path).ok();

        let mut bad = good;
        let last = bad.len() - 1;
        bad[last] ^= 0xFF;
        let path = write_temp("block", &bad);
        let pack = AsteroidPack::open(&path).expect("index is intact");
        assert!(pack.state_km(20_000_433, 0.0).is_ok());
        assert!(matches!(
            pack.state_km(20_007_726, 0.0),
            Err(EphemerisError::CorruptKernel { .. })
        ));
        std::fs::remove_file(path).ok();
    }

    #[test]
    fn backend_prefers_bsp_and_adds_the_center_for_packed_bodies() {
        use crate::daf::{build_daf_spk_bytes, DafSegmentInput};
        use crate::spk::{AniseSpkBackend, SpkSource as _};

        let fixed = |target_id, center_id, x: f64| {
            let (start, end) = (-4.0 * YEAR_S, 4.0 * YEAR_S);
            DafSegmentInput {
                name: format!("FIXED_{target_id}"),
                target_id,
                center_id,
                frame_id: 1,
                spk_type: 2,
                start_et_s: start,
                end_et_s: end,
                data_words: vec![
                    0.0, end, x, 0.0, 0.0, 0.0, 0.0, 0.0, start, end - start, 8.0, 1.0,
                ],
            }
        };
        let bsp = build_daf_spk_bytes(
            "T",
            "",
            &[fixed(10, 0, 1000.0), fixed(399, 0, 5000.0), fixed(20_000_433, 10, 7.0)],
        )
        .expect("bsp");
        let path = write_temp("backend", &sample_pack());
        let pack = AsteroidPack::open(&path).expect("open");
        let (raw, _) = pack.state_km(20_007_726, 0.0).expect("raw state");
        let backend = AniseSpkBackend::from_named_bytes(&[("t".to_owned(), bsp)])
            .expect("backend")
            .with_asteroid_pack(pack);
        let state = |target, observer| {
            backend
                .state_icrf_km(target, observer, JD_J2000)
                .expect("state")
                .pos_km
        };

        assert_eq!(state(20_000_433, 10), [7.0, 0.0, 0.0]);
        assert_eq!(state(20_007_726, 10), raw);
        assert!((state(20_007_726, 399)[0] - (raw[0] - 4000.0)).abs() < 1e-6);
        assert_eq!(state(399, 20_007_726), state(20_007_726, 399).map(|x| -x));
        let between = state(20_007_726, 20_000_433)[0];
        assert!((between - (raw[0] - 7.0)).abs() < 1e-6);
        assert!(matches!(
            backend.state_icrf_km(20_001_000, 399, JD_J2000),
            Err(EphemerisError::UnsupportedBody { .. })
        ));
        std::fs::remove_file(path).ok();
    }
}
