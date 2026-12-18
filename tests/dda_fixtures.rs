//! Data-dependent (DDA) MS/MS: checks every scan of two public LCMS-9030 Q-TOF runs against
//! ProteoWizard msconvert's output for them.
//!
//! Fixtures: MetaboLights MTBLS13204 (CC0), QC runs acquired in DDA mode, one positive and
//! one negative. The .lcd files are not committed; `python scripts/fetch_public_fixtures.py`
//! fetches them (SHA-256 checked). The reference is `tests/data/<name>.reference.tsv.gz`,
//! written by `scripts/make_dda_reference.py` from pwiz msconvert 3.0.26121 (ed8dc8a) output
//! with Shimadzu's vendor reader: per scan, the metadata pwiz printed and a digest of each
//! array pair as pwiz stored it.
//!
//! Run: `SHIMADZU_PUBLIC_CORPUS=corpus/public cargo test --test dda_fixtures -- --ignored`.

use sage_plus_shimadzu::{LcdFile, Polarity};
use sha2::{Digest, Sha256};
use std::path::PathBuf;

const POS: &str = "QC_2_1_DDA_pos_P2_pos_047";
const NEG: &str = "QC_2_1_DDA_P2_neg_095";

fn corpus() -> PathBuf {
    let dir = PathBuf::from(
        std::env::var_os("SHIMADZU_PUBLIC_CORPUS")
            .expect("set SHIMADZU_PUBLIC_CORPUS to the folder fetch_public_fixtures.py wrote"),
    );
    if dir.is_absolute() {
        dir
    } else {
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join(dir)
    }
}

/// Rows of a reference table, as column name -> value maps.
fn reference(name: &str) -> Vec<std::collections::HashMap<String, String>> {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(format!("{name}.reference.tsv.gz"));
    let gz = std::fs::read(path).unwrap();
    // gzip member written with no optional fields: 10-byte header, deflate data, 8-byte trailer
    assert_eq!(&gz[..4], &[0x1f, 0x8b, 8, 0], "plain gzip header");
    let text = miniz_oxide::inflate::decompress_to_vec(&gz[10..gz.len() - 8]).unwrap();
    let text = String::from_utf8(text).unwrap();
    let mut lines = text.lines();
    let head: Vec<String> = lines
        .next()
        .unwrap()
        .split('\t')
        .map(String::from)
        .collect();
    lines
        .map(|l| {
            head.iter()
                .cloned()
                .zip(l.split('\t').map(String::from))
                .collect()
        })
        .collect()
}

/// pwiz's array pair digest: m/z as 64-bit then intensity as 32-bit little-endian floats.
fn digest(mz: &[f64], intensity: &[f64]) -> String {
    let mut h = Sha256::new();
    for x in mz {
        h.update(x.to_le_bytes());
    }
    for y in intensity {
        h.update((*y as f32).to_le_bytes());
    }
    h.finalize()[..8]
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

/// pwiz prints cvParam values with up to 15 significant digits.
fn close(ours: f64, reference: &str) -> bool {
    let r: f64 = reference.parse().unwrap();
    (ours - r).abs() <= r.abs() * 1e-14
}

fn check(name: &str) {
    let lcd = LcdFile::open(&corpus().join(format!("{name}.lcd"))).expect("open DDA fixture");
    let rows = reference(name);
    assert_eq!(lcd.scan_count(), rows.len(), "scan count");
    assert_eq!(lcd.ms_levels(), vec![1, 2]);
    let mut failures = Vec::new();
    let mut ms2 = 0;
    for r in &rows {
        let scan: usize = r["scan"].parse().unwrap();
        let s = match lcd.spectrum(scan) {
            Ok(s) => s,
            Err(e) => {
                failures.push(format!("scan={scan}: {e}"));
                continue;
            }
        };
        let mut bad = |what: &str, ours: String, theirs: &str| {
            failures.push(format!(
                "scan={scan} {what}: ours {ours} reference {theirs}"
            ))
        };
        let level = lcd.ms_level(scan);
        if level.to_string() != r["ms_level"] {
            bad("ms level", level.to_string(), &r["ms_level"]);
        }
        let polarity = match lcd.polarity(scan) {
            Polarity::Positive => "+",
            Polarity::Negative => "-",
        };
        if polarity != r["polarity"] {
            bad("polarity", polarity.into(), &r["polarity"]);
        }
        match (s.precursor_mz, r["selected_ion_mz"].as_str()) {
            (None, "") => {}
            (Some(mz), want) if !want.is_empty() && close(mz, want) => ms2 += 1,
            (ours, want) => bad("precursor m/z", format!("{ours:?}"), want),
        }
        // Charge is not compared: pwiz reports charge 1 on 13 of the negative run's 484 MS2
        // scans from an SDK call whose input is not in the file's streams (docs/differences.md).
        for (what, ours, col) in [
            (
                "scan start time",
                s.scan_time_ms / 1000.0,
                "scan_start_time",
            ),
            ("base peak m/z", s.base_peak_x, "base_peak_mz"),
            ("base peak intensity", s.base_peak_y, "base_peak_intensity"),
            ("total ion current", s.sum_y, "total_ion_current"),
            ("scan window lower limit", s.min_x, "window_lower"),
            ("scan window upper limit", s.max_x, "window_upper"),
        ] {
            if !close(ours, &r[col]) {
                bad(what, ours.to_string(), &r[col]);
            }
        }
        for (what, (mz, y), n, d) in [
            ("profile", &s.profile, "profile_points", "profile_sha256"),
            (
                "centroid",
                &s.centroid,
                "centroid_points",
                "centroid_sha256",
            ),
        ] {
            if mz.len().to_string() != r[n] || digest(mz, y) != r[d] {
                bad(
                    what,
                    format!("{} points", mz.len()),
                    &format!("{} points", r[n]),
                );
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{name}: {} differences, first: {:#?}",
        failures.len(),
        &failures[..failures.len().min(15)]
    );
    assert!(ms2 > 0, "{name}: no MS2 scans compared");
}

#[test]
#[ignore = "needs the public fixtures: python scripts/fetch_public_fixtures.py"]
fn positive_dda_matches_pwiz() {
    check(POS);
}

#[test]
#[ignore = "needs the public fixtures: python scripts/fetch_public_fixtures.py"]
fn negative_dda_matches_pwiz() {
    check(NEG);
}
