// Reimplemented from black-box study of LabSolutions .lcd data files compared with the oracle's
// output (pwiz msconvert 3.0.26121, ed8dc8a, vendor reader). No vendor code, SDK or DLL was used,
// opened or analysed, and no code was taken from other readers. Every rule below is recorded with
// the fixture it was observed on in docs/differences.md; anything not observed
// there fails closed with Error::Unsupported.

//! Replacement for pwiz's vendor API layer (`ShimadzuReader`) for one .lcd variant: LCMS-9030
//! Q-TOF data in the `QTFL RawData` storage, single scan event, MS1 only, negative polarity.
//!
//! Fixture: `10nmol_Negative_MS_ID_ON_055.lcd` (pwiz `Reader_Shimadzu_Test.data`), called
//! "the fixture" below.

use crate::{Error, Result};
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::Path;
use std::sync::Mutex;

/// Prefix of every reader error.
const WHO: &str = "[Reader_Shimadzu]";

fn unsupported(msg: impl std::fmt::Display) -> Error {
    Error::Unsupported(format!("{WHO} {msg}"))
}

fn malformed(msg: impl std::fmt::Display) -> Error {
    Error::Malformed(format!("{WHO} {msg}"))
}

/// Size of a `Profile Index` / `Centroid Index` record.
const INDEX_RECORD_SIZE: usize = 24;
/// Size of a `Retention Time` record: rt (ms), scan number, scan number.
const RT_RECORD_SIZE: usize = 12;
/// Size of the header in front of every scan in `Profile Data` / `Centroid Data`.
const SCAN_HEADER_SIZE: usize = 64;
/// Bytes between a profile scan header and its first run-length token (observed constant on
/// every scan of the fixture; content not interpreted).
const PROFILE_PREFIX_SIZE: usize = 1360;
/// Width of a profile run-length token and of a profile intensity (bytes).
const PROFILE_TOKEN_WIDTH: u32 = 3;
/// Width of a centroid intensity (bytes); the only width seen on the fixture.
const CENTROID_INTENSITY_WIDTH: u32 = 4;
/// Profile bins come in blocks of this many bins (header fields at 0x30 and 0x34).
const PROFILE_BLOCK_BINS: u64 = 512;
/// Raw time units per profile bin: bin `b` is at time `b << 32` (in 1e-12 units).
const BIN_TIME: f64 = 4_294_967_296.0;
/// Scale of raw times and calibrant times: 1e12 raw units per calibration time unit.
const TIME_SCALE: f64 = 1e12;
/// Scale of m/z values in the parameter streams.
const MZ_SCALE: f64 = 1e9;
/// Numerator of the intensity scale `raw * 100 / divisor` (also the first u64 of
/// `Centroid SumTIC`, which is checked to equal it).
const INTENSITY_NUMERATOR: u64 = 100;
/// `Mass Data Load Format/Profile Load Parameter` of the fixture. The TIC chromatogram rule
/// (5-point triangular smoothing) was observed with these settings only.
const PROFILE_LOAD_PARAMETER: [u8; 56] = [
    0x02, 0x00, 0x00, 0x00, 0x09, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x05, 0x00, 0x00, 0x00, 0x00, 0x00, 0x01, 0x00, 0x00, 0x00, 0x02, 0x00, 0x05, 0x00, 0x50, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

/// Scan polarity (pwiz `Shimadzu::Polarity`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Polarity {
    /// Positive ions.
    Positive,
    /// Negative ions.
    Negative,
}

/// sqrt(m/z) = intercept + slope * t, t = raw time / 1e12. The least-squares line through the
/// calibrant points of the polarity's third `TOF Calibration Table` entry (observed: it
/// reproduces every m/z of the fixture after rounding to 4 decimals; entries 1 and 2 do not).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Calibration {
    /// Line intercept.
    pub intercept: f64,
    /// Line slope.
    pub slope: f64,
}

impl Calibration {
    /// Least-squares fit of sqrt(m/z) on time. `points` are (m/z * 1e9, time * 1e12).
    pub fn fit(points: &[(u64, u64)]) -> Result<Self> {
        if points.len() < 2 {
            return Err(unsupported(format!(
                "TOF calibration table has {} point(s); at least 2 needed",
                points.len()
            )));
        }
        let n = points.len() as f64;
        let (mut sx, mut sy, mut sxx, mut sxy) = (0.0, 0.0, 0.0, 0.0);
        for &(mz, t) in points {
            let x = t as f64 / TIME_SCALE;
            let y = (mz as f64 / MZ_SCALE).sqrt();
            sx += x;
            sy += y;
            sxx += x * x;
            sxy += x * y;
        }
        let den = n * sxx - sx * sx;
        if den == 0.0 || !den.is_finite() {
            return Err(malformed("TOF calibration table points are degenerate"));
        }
        let slope = (n * sxy - sx * sy) / den;
        let intercept = (sy - slope * sx) / n;
        Ok(Calibration { intercept, slope })
    }

    /// Unrounded m/z at calibration time `t`.
    pub fn mz_at(&self, t: f64) -> f64 {
        let r = self.intercept + self.slope * t;
        r * r
    }

    /// m/z of a profile bin, rounded as the vendor reports it.
    pub fn bin_mz(&self, bin: u64) -> f64 {
        round4(self.mz_at(bin as f64 * BIN_TIME / TIME_SCALE))
    }

    /// m/z of a raw centroid time, rounded as the vendor reports it.
    pub fn time_mz(&self, raw_time: u64) -> f64 {
        round4(self.mz_at(raw_time as f64 / TIME_SCALE))
    }
}

/// Rounding to 4 decimals, bit-identical to the oracle's values (`round(x * 1e4) * 1e-4`).
pub fn round4(x: f64) -> f64 {
    (x * 1e4).round() * 1e-4
}

/// Header in front of each scan in `Profile Data` / `Centroid Data` (64 bytes, little endian).
#[derive(Clone, Copy, Debug)]
struct ScanHeader {
    /// 0x00: 1-based scan number.
    scan_number: u32,
    /// 0x08: base peak time (centroid: raw time; profile: bin).
    base_peak_x: u64,
    /// 0x10: base peak raw intensity.
    base_peak_y: u32,
    /// 0x14: 0-based scan index.
    scan_index: u32,
    /// 0x18: bytes after the header.
    payload_size: u32,
    /// 0x1C..0x24: four u16 codes; the fixture has (1, 1, 2, 1) for profile and (1, 1, 2, 0)
    /// for centroid scans: segment, event, polarity/MS1 code (2), profile flag.
    codes: [u16; 4],
    /// 0x24: value width in bytes.
    value_width: u32,
    /// 0x28 / 0x2C: profile bins of the acquisition window.
    window_bins: (u32, u32),
    /// 0x30 / 0x34: profile stream start and end, in blocks of 512 bins.
    block_range: (u32, u32),
}

fn u16_at(b: &[u8], o: usize) -> u16 {
    u16::from_le_bytes([b[o], b[o + 1]])
}
fn u32_at(b: &[u8], o: usize) -> u32 {
    u32::from_le_bytes(b[o..o + 4].try_into().expect("4 bytes"))
}
fn u64_at(b: &[u8], o: usize) -> u64 {
    u64::from_le_bytes(b[o..o + 8].try_into().expect("8 bytes"))
}
fn u24_at(b: &[u8], o: usize) -> u32 {
    u32::from(b[o]) | u32::from(b[o + 1]) << 8 | u32::from(b[o + 2]) << 16
}

impl ScanHeader {
    fn parse(b: &[u8]) -> Self {
        ScanHeader {
            scan_number: u32_at(b, 0x00),
            base_peak_x: u64_at(b, 0x08),
            base_peak_y: u32_at(b, 0x10),
            scan_index: u32_at(b, 0x14),
            payload_size: u32_at(b, 0x18),
            codes: [
                u16_at(b, 0x1C),
                u16_at(b, 0x1E),
                u16_at(b, 0x20),
                u16_at(b, 0x22),
            ],
            value_width: u32_at(b, 0x24),
            window_bins: (u32_at(b, 0x28), u32_at(b, 0x2C)),
            block_range: (u32_at(b, 0x30), u32_at(b, 0x34)),
        }
    }
}

/// A minimal protocol-buffers wire-format field (the parameter streams use it).
#[derive(Clone, Debug)]
enum PbValue<'a> {
    Varint(u64),
    Bytes(&'a [u8]),
}

fn pb_varint(b: &[u8], i: &mut usize) -> Option<u64> {
    let mut r = 0u64;
    for shift in (0..64).step_by(7) {
        let c = *b.get(*i)?;
        *i += 1;
        r |= u64::from(c & 0x7F) << shift;
        if c & 0x80 == 0 {
            return Some(r);
        }
    }
    None
}

/// Top-level fields of a wire-format message, or `None` if it is not one (only wire types 0
/// and 2 occur in the streams read here).
fn pb_fields(b: &[u8]) -> Option<Vec<(u64, PbValue<'_>)>> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < b.len() {
        let key = pb_varint(b, &mut i)?;
        let (field, wire) = (key >> 3, key & 7);
        match wire {
            0 => out.push((field, PbValue::Varint(pb_varint(b, &mut i)?))),
            2 => {
                let len = usize::try_from(pb_varint(b, &mut i)?).ok()?;
                let end = i.checked_add(len)?;
                out.push((field, PbValue::Bytes(b.get(i..end)?)));
                i = end;
            }
            _ => return None,
        }
    }
    Some(out)
}

fn pb_messages<'a>(fields: &[(u64, PbValue<'a>)], field: u64) -> Vec<&'a [u8]> {
    fields
        .iter()
        .filter_map(|(f, v)| match v {
            PbValue::Bytes(b) if *f == field => Some(*b),
            _ => None,
        })
        .collect()
}

fn pb_varints(fields: &[(u64, PbValue<'_>)], field: u64) -> Vec<u64> {
    fields
        .iter()
        .filter_map(|(f, v)| match v {
            PbValue::Varint(x) if *f == field => Some(*x),
            _ => None,
        })
        .collect()
}

/// The one scan event of `QTFL RawData/Mass Parameters`.
#[derive(Clone, Copy, Debug)]
struct ScanEvent {
    /// Field 140: intensity divisor (raw * 100 / divisor).
    intensity_divisor: u64,
    /// Fields 80 and 90: acquisition window, m/z * 1e9.
    window: (u64, u64),
}

fn parse_mass_parameters(b: &[u8]) -> Result<ScanEvent> {
    const MAGIC: &[u8] = b"CQTFLParameters\0";
    if b.len() < 64 || !b.starts_with(MAGIC) {
        return Err(unsupported(
            "QTFL RawData/Mass Parameters does not start with the 64-byte CQTFLParameters header",
        ));
    }
    let bad = || malformed("QTFL RawData/Mass Parameters is not a parameter record");
    let top = pb_fields(&b[64..]).ok_or_else(bad)?;
    let groups = pb_messages(&top, 120);
    let events: Vec<&[u8]> = groups
        .iter()
        .map(|g| pb_fields(g).map(|f| pb_messages(&f, 10)))
        .collect::<Option<Vec<_>>>()
        .ok_or_else(bad)?
        .into_iter()
        .flatten()
        .collect();
    if events.len() != 1 {
        return Err(unsupported(format!(
            "{} scan events in QTFL RawData/Mass Parameters; only single-event acquisitions are supported",
            events.len()
        )));
    }
    let ev = pb_fields(events[0]).ok_or_else(bad)?;
    let one = |field: u64, what: &str| -> Result<u64> {
        match pb_varints(&ev, field).as_slice() {
            [v] => Ok(*v),
            _ => Err(unsupported(format!(
                "scan event has no single {what} (field {field}) in QTFL RawData/Mass Parameters"
            ))),
        }
    };
    let intensity_divisor = one(140, "intensity divisor")?;
    if intensity_divisor == 0 {
        return Err(malformed("scan event intensity divisor is 0"));
    }
    if intensity_divisor % 2 == 0 {
        // raw * 100 / divisor can then end in exactly .5; the vendor's tie rule is unknown
        return Err(unsupported(format!(
            "intensity divisor {intensity_divisor} is even; only odd divisors (no rounding ties) were verified"
        )));
    }
    let window = (one(80, "window start")?, one(90, "window end")?);
    Ok(ScanEvent {
        intensity_divisor,
        window,
    })
}

/// Negative-polarity calibration: field 20 of `LCMSQTOF Tuning/TOF Calibration Table` holds
/// three tables of calibrant points (field 20: {10: m/z * 1e9, 20: time * 1e12, 30: name});
/// the third reproduces the fixture.
fn parse_negative_calibration(b: &[u8]) -> Result<Calibration> {
    let bad = || malformed("LCMSQTOF Tuning/TOF Calibration Table is not a parameter record");
    let top = pb_fields(b).ok_or_else(bad)?;
    let tables = pb_messages(&top, 20);
    if tables.len() != 3 {
        return Err(unsupported(format!(
            "{} negative-mode TOF calibration tables; the reader was verified with 3 (it uses the third)",
            tables.len()
        )));
    }
    let table = pb_fields(tables[2]).ok_or_else(bad)?;
    let mut points = Vec::new();
    for p in pb_messages(&table, 20) {
        let p = pb_fields(p).ok_or_else(bad)?;
        match (pb_varints(&p, 10).as_slice(), pb_varints(&p, 20).as_slice()) {
            ([mz], [t]) => points.push((*mz, *t)),
            _ => return Err(bad()),
        }
    }
    Calibration::fit(&points)
}

/// `File Property`: the analysis date (`dwLowDateTime`/`dwHighDateTime`, a FILETIME) as
/// seconds since the Unix epoch of its wall-clock value, or `None` when absent or zero.
fn parse_analysis_date(b: &[u8]) -> Option<i64> {
    let text: String = b.iter().map(|&c| c as char).collect();
    let field = |name: &str| -> Option<u64> {
        let open = format!("<{name}>");
        let start = text.find(&open)? + open.len();
        let end = start + text[start..].find('<')?;
        text[start..end].trim().parse().ok()
    };
    let ft = (field("dwHighDateTime")? << 32) | field("dwLowDateTime")?;
    if ft == 0 {
        return None;
    }
    Some((ft / 10_000_000) as i64 - 11_644_473_600)
}

/// `GUMM_Information/GUMMSubStg/SystemInformation` (UTF-16LE XML): the system name is the
/// first `<IN>` element.
fn parse_system_name(b: &[u8]) -> Option<String> {
    let units: Vec<u16> = b
        .as_chunks::<2>()
        .0
        .iter()
        .map(|&c| u16::from_le_bytes(c))
        .collect();
    let text = String::from_utf16_lossy(&units);
    let start = text.find("<IN>")? + 4;
    let end = start + text[start..].find("</IN>")?;
    Some(text[start..end].to_string())
}

/// Per-scan entry of the index.
#[derive(Clone, Copy, Debug)]
struct ScanEntry {
    rt_ms: u32,
    profile_offset: u64,
    centroid_offset: u64,
    /// `Profile TIC`: sum of the raw profile intensities (checked on decode).
    profile_tic: u64,
}

/// A decoded scan in pwiz `Shimadzu::Spectrum` terms.
#[derive(Clone, Debug, Default)]
pub struct QtofSpectrum {
    /// Scan time in milliseconds (pwiz `getScanTime`).
    pub scan_time_ms: f64,
    /// pwiz `getMinX` / `getMaxX`.
    pub min_x: f64,
    /// pwiz `getMaxX`.
    pub max_x: f64,
    /// pwiz `getBasePeakX`.
    pub base_peak_x: f64,
    /// pwiz `getBasePeakY`.
    pub base_peak_y: f64,
    /// pwiz `getSumY`.
    pub sum_y: f64,
    /// Profile points (m/z, intensity), window end points included.
    pub profile: (Vec<f64>, Vec<f64>),
    /// Centroid points (m/z, intensity).
    pub centroid: (Vec<f64>, Vec<f64>),
    /// Selected ion m/z of an MS2 scan (pwiz `getPrecursorInfo`); `None` for MS1.
    pub precursor_mz: Option<f64>,
}

/// An open QTFL .lcd file (pwiz `ShimadzuReader`).
pub struct LcdFile {
    cfb: Mutex<cfb::CompoundFile<File>>,
    system_name: String,
    analysis_date: Option<i64>,
    scans: Vec<ScanEntry>,
    /// `Centroid SumTIC`: (rt ms, TIC) per scan.
    sum_tic: Vec<(u32, u64)>,
    tic_verified: bool,
    calibration: Calibration,
    event: ScanEvent,
}

fn read_stream(c: &mut cfb::CompoundFile<File>, path: &str) -> Result<Vec<u8>> {
    let mut s = c
        .open_stream(path)
        .map_err(|e| malformed(format!("cannot open stream {path}: {e}")))?;
    let mut b = Vec::new();
    s.read_to_end(&mut b)
        .map_err(|e| malformed(format!("cannot read stream {path}: {e}")))?;
    Ok(b)
}

fn records(b: &[u8], size: usize, what: &str) -> Result<usize> {
    if !b.len().is_multiple_of(size) {
        return Err(malformed(format!(
            "{what} size {} is not a multiple of {size}",
            b.len()
        )));
    }
    Ok(b.len() / size)
}

impl LcdFile {
    /// Opens `path` and checks every precondition the reader was verified under.
    pub fn open(path: &Path) -> Result<Self> {
        let mut c =
            cfb::open(path).map_err(|e| malformed(format!("not an OLE2 compound file ({e})")))?;
        if !c.is_storage("/QTFL RawData") {
            let variant = if c.is_storage("/TTFL Raw Data") {
                "IT-TOF (TTFL Raw Data)"
            } else if c.is_storage("/GCMS Raw Data") {
                "GC-MS"
            } else if c.exists("/Mass Raw Data") || c.exists("/TLM Raw Data") {
                "quadrupole LC-MS (triple quadrupole SRM or single quadrupole)"
            } else {
                "no mass spectrometer data"
            };
            return Err(unsupported(format!(
                "only LCMS-9030 Q-TOF data (QTFL RawData) is supported; this file holds {variant}"
            )));
        }
        let stream_len =
            |c: &mut cfb::CompoundFile<File>, p: &str| c.entry(p).map(|e| e.len()).unwrap_or(0);
        if stream_len(&mut c, "/QTFL RawData/DDA") != 0 {
            return Err(unsupported(
                "data-dependent MS/MS acquisitions (QTFL RawData/DDA) are not supported: no oracle fixture has MS2 spectra",
            ));
        }

        let event = parse_mass_parameters(&read_stream(&mut c, "/QTFL RawData/Mass Parameters")?)?;
        let calibration = parse_negative_calibration(&read_stream(
            &mut c,
            "/LCMSQTOF Tuning/TOF Calibration Table",
        )?)?;

        let pidx = read_stream(&mut c, "/QTFL RawData/Profile Index")?;
        let cidx = read_stream(&mut c, "/QTFL RawData/Centroid Index")?;
        let rt = read_stream(&mut c, "/QTFL RawData/Retention Time")?;
        let ptic = read_stream(&mut c, "/QTFL RawData/Profile TIC")?;
        let sumtic = read_stream(&mut c, "/QTFL RawData/Centroid SumTIC")?;
        let n = records(&pidx, INDEX_RECORD_SIZE, "QTFL RawData/Profile Index")?;
        let counts = [
            records(&cidx, INDEX_RECORD_SIZE, "QTFL RawData/Centroid Index")?,
            records(&rt, RT_RECORD_SIZE, "QTFL RawData/Retention Time")?,
            records(&ptic, 8, "QTFL RawData/Profile TIC")?,
        ];
        if counts.iter().any(|&k| k != n) {
            return Err(malformed(format!(
                "scan counts disagree: profile index {n}, centroid index {}, retention time {}, profile TIC {}",
                counts[0], counts[1], counts[2]
            )));
        }
        if sumtic.len() != 8 + 16 * n || u64_at(&sumtic, 0) != INTENSITY_NUMERATOR {
            return Err(unsupported(
                "QTFL RawData/Centroid SumTIC layout differs from the verified one (u64 100, then one 16-byte record per scan)",
            ));
        }

        let mut scans = Vec::with_capacity(n);
        let mut sum_tic = Vec::with_capacity(n);
        for i in 0..n {
            let p = &pidx[i * INDEX_RECORD_SIZE..];
            let q = &cidx[i * INDEX_RECORD_SIZE..];
            let r = &rt[i * RT_RECORD_SIZE..];
            let s = &sumtic[8 + i * 16..];
            let scan = i as u32 + 1;
            // index records: offset, scan index, ..., scan index, event 1
            for (rec, what) in [(p, "Profile Index"), (q, "Centroid Index")] {
                if u32_at(rec, 8) != i as u32 || u32_at(rec, 16) != i as u32 {
                    return Err(malformed(format!(
                        "QTFL RawData/{what} record {i} is not in scan order"
                    )));
                }
                if u32_at(rec, 20) != 1 {
                    return Err(unsupported(format!(
                        "QTFL RawData/{what} record {i} has scan event {}; only event 1 is supported",
                        u32_at(rec, 20)
                    )));
                }
            }
            if u32_at(r, 4) != scan || u32_at(s, 4) != scan || u32_at(s, 0) != u32_at(r, 0) {
                return Err(malformed(format!(
                    "QTFL RawData/Retention Time or Centroid SumTIC record {i} is out of scan order"
                )));
            }
            scans.push(ScanEntry {
                rt_ms: u32_at(r, 0),
                profile_offset: u64_at(p, 0),
                centroid_offset: u64_at(q, 0),
                profile_tic: u64_at(&ptic, i * 8),
            });
            sum_tic.push((u32_at(s, 0), u64_at(s, 8)));
        }

        let profile_load = c
            .exists("/Mass Data Load Format/Profile Load Parameter")
            .then(|| read_stream(&mut c, "/Mass Data Load Format/Profile Load Parameter"))
            .transpose()?;
        let tic_verified = profile_load.as_deref() == Some(&PROFILE_LOAD_PARAMETER[..]);

        let system_name = if c.exists("/GUMM_Information/GUMMSubStg/SystemInformation") {
            parse_system_name(&read_stream(
                &mut c,
                "/GUMM_Information/GUMMSubStg/SystemInformation",
            )?)
        } else {
            None
        }
        .ok_or_else(|| {
            unsupported("no system name (<IN> of GUMM_Information/GUMMSubStg/SystemInformation)")
        })?;
        let analysis_date = if c.exists("/File Property") {
            parse_analysis_date(&read_stream(&mut c, "/File Property")?)
        } else {
            None
        };

        let file = LcdFile {
            cfb: Mutex::new(c),
            system_name,
            analysis_date,
            scans,
            sum_tic,
            tic_verified,
            calibration,
            event,
        };
        // every scan header must match the verified layout before any output is written
        for scan in 1..=file.scans.len() {
            file.headers(scan)?;
        }
        Ok(file)
    }

    /// pwiz `getSystemName`.
    pub fn system_name(&self) -> &str {
        &self.system_name
    }

    /// pwiz `getAnalysisDate`: wall-clock seconds since the Unix epoch.
    pub fn analysis_date(&self) -> Option<i64> {
        self.analysis_date
    }

    /// pwiz `getScanCount`.
    pub fn scan_count(&self) -> usize {
        self.scans.len()
    }

    /// pwiz `getMSLevels` (MS1 only is verified; see [`LcdFile::open`]).
    pub fn ms_levels(&self) -> Vec<i32> {
        if self.scans.is_empty() {
            Vec::new()
        } else {
            vec![1]
        }
    }

    /// pwiz `getSpectrumInfo(scan).msLevel`.
    pub fn ms_level(&self, _scan: usize) -> i32 {
        1
    }

    /// pwiz `getPolarity` (negative is the only verified polarity).
    pub fn polarity(&self, _scan: usize) -> Polarity {
        Polarity::Negative
    }

    /// The calibration in use.
    pub fn calibration(&self) -> Calibration {
        self.calibration
    }

    fn read_at(&self, stream: &str, offset: u64, len: usize) -> Result<Vec<u8>> {
        let mut c = self
            .cfb
            .lock()
            .map_err(|_| malformed("compound file lock poisoned"))?;
        let mut s = c
            .open_stream(stream)
            .map_err(|e| malformed(format!("cannot open stream {stream}: {e}")))?;
        s.seek(SeekFrom::Start(offset))
            .map_err(|e| malformed(format!("cannot seek in {stream}: {e}")))?;
        let mut b = vec![0u8; len];
        s.read_exact(&mut b)
            .map_err(|e| malformed(format!("{stream}: scan record past end of stream ({e})")))?;
        Ok(b)
    }

    fn header(&self, stream: &str, offset: u64) -> Result<ScanHeader> {
        Ok(ScanHeader::parse(&self.read_at(
            stream,
            offset,
            SCAN_HEADER_SIZE,
        )?))
    }

    /// Profile and centroid headers of `scan` (1-based), checked against the verified layout.
    fn headers(&self, scan: usize) -> Result<(ScanHeader, ScanHeader)> {
        let e = &self.scans[scan - 1];
        let p = self.header("/QTFL RawData/Profile Data", e.profile_offset)?;
        let c = self.header("/QTFL RawData/Centroid Data", e.centroid_offset)?;
        for (h, profile) in [(&p, true), (&c, false)] {
            let what = if profile { "profile" } else { "centroid" };
            if h.scan_number as usize != scan || h.scan_index as usize != scan - 1 {
                return Err(malformed(format!(
                    "{what} record of scan {scan} has scan number {}",
                    h.scan_number
                )));
            }
            let expected = [1, 1, 2, u16::from(profile)];
            if h.codes != expected {
                return Err(unsupported(format!(
                    "scan {scan}: {what} header codes {:?}; only {expected:?} (single segment and event, MS1, negative polarity) were verified",
                    h.codes
                )));
            }
            let width = if profile {
                PROFILE_TOKEN_WIDTH
            } else {
                CENTROID_INTENSITY_WIDTH
            };
            if h.value_width != width {
                return Err(unsupported(format!(
                    "scan {scan}: {what} value width {} bytes; only {width} was verified",
                    h.value_width
                )));
            }
        }
        if p.window_bins != c.window_bins {
            return Err(malformed(format!(
                "scan {scan}: profile and centroid windows differ"
            )));
        }
        Ok((p, c))
    }

    fn scale(&self, raw: u64) -> u64 {
        // round half up of raw * 100 / divisor (no ties: see the differences file)
        let d = self.event.intensity_divisor;
        (raw * 2 * INTENSITY_NUMERATOR + d) / (2 * d)
    }

    /// pwiz `getSpectrum(scan)` with both data kinds decoded.
    pub fn spectrum(&self, scan: usize) -> Result<QtofSpectrum> {
        if scan == 0 || scan > self.scans.len() {
            return Err(malformed(format!("scan {scan} out of range")));
        }
        let e = self.scans[scan - 1];
        let (ph, ch) = self.headers(scan)?;
        let cal = &self.calibration;
        let min_x = self.event.window.0 as f64 / MZ_SCALE;
        let max_x = self.event.window.1 as f64 / MZ_SCALE;
        let (lo_bin, hi_bin) = (u64::from(ph.window_bins.0), u64::from(ph.window_bins.1));

        // centroid: N u64 raw times then N u32 raw intensities
        let cp = self.read_at(
            "/QTFL RawData/Centroid Data",
            e.centroid_offset + SCAN_HEADER_SIZE as u64,
            ch.payload_size as usize,
        )?;
        let rec = 8 + CENTROID_INTENSITY_WIDTH as usize;
        if !cp.len().is_multiple_of(rec) {
            return Err(malformed(format!(
                "scan {scan}: centroid payload {} is not a multiple of {rec}",
                cp.len()
            )));
        }
        let n = cp.len() / rec;
        let mut c_mz = Vec::with_capacity(n);
        let mut c_int = Vec::with_capacity(n);
        let mut raw_max = 0u32;
        let mut base_peak_found = false;
        let mut sum_y = 0u64;
        for i in 0..n {
            let x = u64_at(&cp, i * 8);
            let y = u32_at(&cp, n * 8 + i * 4);
            raw_max = raw_max.max(y);
            base_peak_found |= x == ch.base_peak_x && y == ch.base_peak_y;
            let yi = self.scale(u64::from(y));
            sum_y += yi;
            c_mz.push(cal.time_mz(x));
            c_int.push(yi as f64);
        }
        if n == 0 {
            return Err(unsupported(format!(
                "scan {scan} has no centroid peaks; empty scans were not observed"
            )));
        }
        if raw_max != ch.base_peak_y || !base_peak_found {
            return Err(malformed(format!(
                "scan {scan}: centroid base peak in the header is not the most intense peak"
            )));
        }

        // profile: prefix, then 24-bit tokens from bin block_lo * 512 to block_hi * 512.
        // A token with bit 23 set skips (value & 0x7FFFFF) + 1 empty bins; any other token
        // v is followed by v + 1 intensities for consecutive bins.
        let pp = self.read_at(
            "/QTFL RawData/Profile Data",
            e.profile_offset + SCAN_HEADER_SIZE as u64,
            ph.payload_size as usize,
        )?;
        if pp.len() < PROFILE_PREFIX_SIZE {
            return Err(malformed(format!("scan {scan}: profile payload too short")));
        }
        let start_bin = u64::from(ph.block_range.0) * PROFILE_BLOCK_BINS;
        let end_bin = u64::from(ph.block_range.1) * PROFILE_BLOCK_BINS;
        let token = |i: usize| -> Result<u32> {
            if i + 3 > pp.len() {
                return Err(malformed(format!(
                    "scan {scan}: profile data ends inside a run"
                )));
            }
            Ok(u24_at(&pp, i))
        };
        let mut i = PROFILE_PREFIX_SIZE;
        let mut bin = start_bin;
        let mut runs: Vec<(u64, Vec<u32>)> = Vec::new();
        let mut raw_sum = 0u64;
        while bin < end_bin {
            let v = token(i)?;
            i += 3;
            if v & 0x80_0000 != 0 {
                bin += u64::from(v & 0x7F_FFFF) + 1;
            } else {
                let mut vals = Vec::with_capacity(v as usize + 1);
                for _ in 0..=v {
                    let y = token(i)?;
                    i += 3;
                    raw_sum += u64::from(y);
                    vals.push(y);
                }
                let len = vals.len() as u64;
                runs.push((bin, vals));
                bin += len;
            }
        }
        if bin != end_bin || pp.len() - i > 3 || pp[i..].iter().any(|&b| b != 0) {
            return Err(malformed(format!(
                "scan {scan}: profile data does not end at bin {end_bin} followed by padding"
            )));
        }
        if raw_sum != e.profile_tic {
            return Err(malformed(format!(
                "scan {scan}: decoded profile intensities sum to {raw_sum}, Profile TIC says {}",
                e.profile_tic
            )));
        }
        if runs.is_empty() {
            return Err(unsupported(format!(
                "scan {scan} has no profile data; empty scans were not observed"
            )));
        }
        // points: window start, each run with a zero before and after it (runs that touch
        // share no zero), window end
        let mut points: Vec<(u64, u64)> = Vec::new();
        for (k, (start, vals)) in runs.iter().enumerate() {
            let end = start + vals.len() as u64; // exclusive
            let prev_end = k.checked_sub(1).map(|j| runs[j].0 + runs[j].1.len() as u64);
            if *start <= lo_bin + 1 || end + 1 >= hi_bin {
                return Err(unsupported(format!(
                    "scan {scan}: profile run at bins {start}..{end} touches the acquisition window edge; not observed"
                )));
            }
            match prev_end {
                Some(pe) if pe == *start => {}
                Some(pe) if pe + 1 == *start => {
                    return Err(unsupported(format!(
                        "scan {scan}: profile runs separated by one empty bin at {pe}; not observed"
                    )));
                }
                _ => points.push((start - 1, 0)),
            }
            for (j, &y) in vals.iter().enumerate() {
                let yi = self.scale(u64::from(y));
                if yi == 0 && y != 0 {
                    return Err(unsupported(format!(
                        "scan {scan}: raw profile intensity {y} rounds to 0; not observed"
                    )));
                }
                points.push((start + j as u64, yi));
            }
            let next_start = runs.get(k + 1).map(|r| r.0);
            if next_start != Some(end) {
                points.push((end, 0));
            }
        }
        let mut p_mz = Vec::with_capacity(points.len() + 2);
        let mut p_int = Vec::with_capacity(points.len() + 2);
        p_mz.push(min_x);
        p_int.push(0.0);
        for (b, y) in points {
            p_mz.push(cal.bin_mz(b));
            p_int.push(y as f64);
        }
        p_mz.push(max_x);
        p_int.push(0.0);

        Ok(QtofSpectrum {
            scan_time_ms: f64::from(e.rt_ms),
            min_x,
            max_x,
            base_peak_x: cal.time_mz(ch.base_peak_x),
            base_peak_y: self.scale(u64::from(ch.base_peak_y)) as f64,
            sum_y: sum_y as f64,
            profile: (p_mz, p_int),
            centroid: (c_mz, c_int),
            precursor_mz: None,
        })
    }

    /// pwiz `getTIC(ms1Only)`: times in seconds and intensities.
    ///
    /// `ms1_only` (Reader::Config `globalChromatogramsAreMs1Only`, not reachable from msconvert)
    /// is refused: the oracle cannot run it, and pwiz's own reference for it (written by
    /// 3.0.25282) has a different time axis (0.02 per 200 ms scan, in minutes), so the vendor
    /// behaviour is unknown.
    pub fn tic(&self, ms1_only: bool) -> Result<(Vec<f64>, Vec<f64>)> {
        if ms1_only {
            return Err(unsupported(
                "TIC chromatogram with globalChromatogramsAreMs1Only: the vendor time axis for this mode is not verified",
            ));
        }
        if !self.tic_verified {
            return Err(unsupported(
                "TIC chromatogram: Mass Data Load Format/Profile Load Parameter differs from the verified settings, so the vendor's chromatogram smoothing is unknown",
            ));
        }
        // 5-point triangular smoothing of Centroid SumTIC with weights (1 2 3 2 1) / 9, ends
        // repeated, accumulated in f64 from the earliest point, then floored. The f64
        // rounding matters: 8 of the fixture's 9 sums that are exact multiples of 9 come out
        // just below the integer and floor to one less, as the oracle's do.
        const WEIGHTS: [f64; 5] = [1.0 / 9.0, 2.0 / 9.0, 3.0 / 9.0, 2.0 / 9.0, 1.0 / 9.0];
        let n = self.sum_tic.len();
        let mut t = Vec::with_capacity(n);
        let mut v = Vec::with_capacity(n);
        for (k, &(rt, _)) in self.sum_tic.iter().enumerate() {
            let mut acc = 0.0f64;
            for (j, w) in WEIGHTS.iter().enumerate() {
                let i = (k + j).saturating_sub(2).min(n - 1);
                acc += self.sum_tic[i].1 as f64 * w;
            }
            t.push(f64::from(rt) / 1000.0);
            v.push(acc.floor());
        }
        Ok((t, v))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round4_matches_oracle_bits() {
        assert_eq!(round4(102.95100000000001), 102.95100000000001);
        assert_eq!(round4(102.951_000_3), 0.0001 * 1_029_510.0);
        assert_eq!(round4(126.905_49), 126.9055);
    }

    #[test]
    fn fixture_calibration_line() {
        // negative table 3 of the fixture (observed values)
        let pts = [
            (126_904_973_000, 529_495_765_958_000),
            (426_693_459_000, 969_245_377_062_502),
            (876_376_188_000, 1_388_193_774_357_708),
            (1_475_953_160_000, 1_800_932_422_037_012),
            (1_625_847_403_000, 1_890_071_783_910_932),
        ];
        let c = Calibration::fit(&pts).unwrap();
        assert!((c.intercept + 0.042_742_24).abs() < 1e-8, "{c:?}");
        assert!((c.slope - 0.021_356_09).abs() < 1e-8, "{c:?}");
        // scan 1 base peak of the fixture: raw time 529496444447541 -> 126.9055
        assert_eq!(c.time_mz(529_496_444_447_541), 126.9055);
        assert!(Calibration::fit(&pts[..1]).is_err());
    }

    #[test]
    fn pb_wire_format() {
        // {10: 300, 20: {10: 1}}
        let b = [0x50, 0xAC, 0x02, 0xA2, 0x01, 0x02, 0x50, 0x01];
        let f = pb_fields(&b).unwrap();
        assert_eq!(pb_varints(&f, 10), vec![300]);
        let inner = pb_messages(&f, 20);
        assert_eq!(pb_varints(&pb_fields(inner[0]).unwrap(), 10), vec![1]);
        assert!(pb_fields(&[0x51, 0, 0, 0, 0, 0, 0, 0, 0]).is_none());
    }

    #[test]
    fn filetime_wall_clock() {
        let fp =
            b"<dwLowDateTime>1545337096</dwLowDateTime><dwHighDateTime>30630377</dwHighDateTime>";
        // 2017-11-20T10:21:42 (fixture)
        assert_eq!(parse_analysis_date(fp), Some(1_511_173_302));
        assert_eq!(
            parse_analysis_date(
                b"<dwLowDateTime>0</dwLowDateTime><dwHighDateTime>0</dwHighDateTime>"
            ),
            None
        );
    }

    #[test]
    fn system_name_from_utf16() {
        let s: Vec<u8> = "<GUD Type=\"SI\"><IN>LCMS</IN><IC>1</IC>"
            .encode_utf16()
            .flat_map(|u| u.to_le_bytes())
            .collect();
        assert_eq!(parse_system_name(&s).as_deref(), Some("LCMS"));
    }
}
