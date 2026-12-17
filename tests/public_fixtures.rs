//! Checks the decoder against ProteoWizard's own reference output for its Shimadzu test data
//! (`pwiz/data/vendor_readers/Shimadzu/Reader_Shimadzu_Test.data` at ed8dc8a, Apache-2.0).
//! The references were written by pwiz msconvert with Shimadzu's vendor reader.
//!
//! The fixtures are not committed. Fetch them with `python scripts/fetch_public_fixtures.py`
//! and run `SHIMADZU_PUBLIC_CORPUS=corpus/public cargo test --test public_fixtures -- --ignored`.

use base64::Engine;
use sage_plus_shimadzu::{Error, LcdFile, Polarity};
use std::path::PathBuf;

const QTOF: &str = "10nmol_Negative_MS_ID_ON_055";
const SRM: &str = "20140312_六mix_column_1 (scheduled) 一个试";

fn corpus() -> PathBuf {
    let dir = std::env::var_os("SHIMADZU_PUBLIC_CORPUS")
        .expect("set SHIMADZU_PUBLIC_CORPUS to the folder fetch_public_fixtures.py wrote");
    let dir = PathBuf::from(dir);
    if dir.is_absolute() {
        dir
    } else {
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join(dir)
    }
}

/// One `<spectrum>` or `<chromatogram>` of a reference mzML: its id, its cvParam values by
/// name and its decoded 32-bit arrays in document order.
struct Element {
    id: String,
    params: Vec<(String, String)>,
    arrays: Vec<Vec<f32>>,
}

impl Element {
    fn param(&self, name: &str) -> f64 {
        self.params
            .iter()
            .find(|(n, _)| n == name)
            .unwrap_or_else(|| panic!("{}: no cvParam {name}", self.id))
            .1
            .parse()
            .unwrap()
    }
}

fn attr<'a>(tag: &'a str, name: &str) -> &'a str {
    let key = format!(" {name}=\"");
    let start = tag.find(&key).map(|i| i + key.len()).unwrap();
    &tag[start..start + tag[start..].find('"').unwrap()]
}

fn decode(binary: &str) -> Vec<f32> {
    let packed = base64::engine::general_purpose::STANDARD
        .decode(binary.trim())
        .unwrap();
    let bytes = miniz_oxide::inflate::decompress_to_vec_zlib(&packed).unwrap();
    bytes
        .as_chunks::<4>()
        .0
        .iter()
        .map(|b| f32::from_le_bytes(*b))
        .collect()
}

fn elements(mzml: &str, tag: &str) -> Vec<Element> {
    let open = format!("<{tag} ");
    let close = format!("</{tag}>");
    let mut out = Vec::new();
    let mut rest = mzml;
    while let Some(i) = rest.find(&open) {
        let end = i + rest[i..].find(&close).unwrap();
        let body = &rest[i..end];
        let id = attr(&body[..body.find('>').unwrap()], "id").to_string();
        let params = body
            .match_indices("<cvParam ")
            .map(|(j, _)| {
                let t = &body[j..j + body[j..].find("/>").unwrap()];
                (attr(t, "name").to_string(), attr(t, "value").to_string())
            })
            .collect();
        let arrays = body
            .match_indices("<binary>")
            .map(|(j, _)| {
                let s = j + "<binary>".len();
                decode(&body[s..s + body[s..].find("</binary>").unwrap()])
            })
            .collect();
        out.push(Element { id, params, arrays });
        rest = &rest[end..];
    }
    out
}

fn reference(name: &str) -> String {
    std::fs::read_to_string(corpus().join(name)).unwrap()
}

/// pwiz prints cvParam values with 15 significant digits, so scalars match to that.
fn assert_close(what: &str, ours: f64, reference: f64) {
    assert!(
        (ours - reference).abs() <= reference.abs() * 1e-14,
        "{what}: ours {ours} reference {reference}"
    );
}

/// Our f64 arrays, written by pwiz as 32-bit floats, must give the reference bits exactly.
fn assert_bits(what: &str, ours: &[f64], reference: &[f32]) {
    assert_eq!(ours.len(), reference.len(), "{what}: array length");
    for (k, (&a, &b)) in ours.iter().zip(reference).enumerate() {
        assert_eq!(
            (a as f32).to_bits(),
            b.to_bits(),
            "{what}[{k}]: ours {a} reference {b}"
        );
    }
}

fn open_qtof() -> LcdFile {
    LcdFile::open(&corpus().join(format!("{QTOF}.lcd"))).expect("open fixture")
}

#[test]
#[ignore = "needs the public fixtures: python scripts/fetch_public_fixtures.py"]
fn profile_spectra_match_pwiz_reference() {
    let lcd = open_qtof();
    let spectra = elements(&reference(&format!("{QTOF}.mzML")), "spectrum");
    assert_eq!(lcd.scan_count(), 150);
    assert_eq!(spectra.len(), lcd.scan_count());
    assert_eq!(lcd.ms_levels(), vec![1]);
    for (i, r) in spectra.iter().enumerate() {
        let scan = i + 1;
        assert_eq!(r.id, format!("scan={scan}"));
        assert_eq!(lcd.ms_level(scan), 1);
        assert_eq!(lcd.polarity(scan), Polarity::Negative);
        let s = lcd.spectrum(scan).unwrap();
        assert_close(
            &format!("{} scan start time", r.id),
            s.scan_time_ms / 1000.0,
            r.param("scan start time"),
        );
        assert_close(
            &format!("{} base peak m/z", r.id),
            s.base_peak_x,
            r.param("base peak m/z"),
        );
        assert_close(
            &format!("{} base peak intensity", r.id),
            s.base_peak_y,
            r.param("base peak intensity"),
        );
        assert_close(
            &format!("{} total ion current", r.id),
            s.sum_y,
            r.param("total ion current"),
        );
        assert_close(
            &format!("{} scan window lower limit", r.id),
            s.min_x,
            r.param("scan window lower limit"),
        );
        assert_close(
            &format!("{} scan window upper limit", r.id),
            s.max_x,
            r.param("scan window upper limit"),
        );
        assert_bits(&format!("{} profile m/z", r.id), &s.profile.0, &r.arrays[0]);
        assert_bits(
            &format!("{} profile intensity", r.id),
            &s.profile.1,
            &r.arrays[1],
        );
    }
}

#[test]
#[ignore = "needs the public fixtures: python scripts/fetch_public_fixtures.py"]
fn centroid_spectra_match_pwiz_vendor_centroiding() {
    let lcd = open_qtof();
    let spectra = elements(&reference(&format!("{QTOF}-centroid.mzML")), "spectrum");
    assert_eq!(spectra.len(), lcd.scan_count());
    for (i, r) in spectra.iter().enumerate() {
        let s = lcd.spectrum(i + 1).unwrap();
        assert_bits(
            &format!("{} centroid m/z", r.id),
            &s.centroid.0,
            &r.arrays[0],
        );
        assert_bits(
            &format!("{} centroid intensity", r.id),
            &s.centroid.1,
            &r.arrays[1],
        );
    }
}

#[test]
#[ignore = "needs the public fixtures: python scripts/fetch_public_fixtures.py"]
fn tic_matches_pwiz_reference() {
    let lcd = open_qtof();
    let chroms = elements(&reference(&format!("{QTOF}.mzML")), "chromatogram");
    let tic = chroms.iter().find(|c| c.id == "TIC").expect("TIC");
    let (t, v) = lcd.tic(false).unwrap();
    assert_bits("TIC time", &t, &tic.arrays[0]);
    assert_bits("TIC intensity", &v, &tic.arrays[1]);
    assert!(matches!(lcd.tic(true), Err(Error::Unsupported(_))));
}

#[test]
#[ignore = "needs the public fixtures: python scripts/fetch_public_fixtures.py"]
fn triple_quadrupole_srm_fails_closed() {
    match LcdFile::open(&corpus().join(format!("{SRM}.lcd"))) {
        Err(Error::Unsupported(m)) => assert!(m.contains("quadrupole"), "{m}"),
        Err(e) => panic!("expected Unsupported, got {e}"),
        Ok(_) => panic!("expected Unsupported, the SRM file opened"),
    }
}
