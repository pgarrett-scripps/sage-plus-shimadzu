//! Pure-Rust reader for Shimadzu LabSolutions `.lcd` files.
//!
//! Supported: LCMS-9030 Q-TOF data in the `QTFL RawData` storage, single scan event, MS1
//! only, negative polarity: profile and centroid spectra, the TIC chromatogram and run
//! metadata. Every other `.lcd` variant fails closed with [`Error::Unsupported`]. The rules
//! and the fixture each was observed on are in `docs/differences.md`.
//!
//! The decoder was moved as is from msconvert-rs (`crates/reader-shimadzu/src/lcd.rs`), a
//! clean-room reimplementation written from the files' data streams next to ProteoWizard
//! msconvert's output; no vendor SDK, DLL or vendor source was used.
//!
//! ```no_run
//! use sage_plus_shimadzu::LcdFile;
//! # fn main() -> sage_plus_shimadzu::Result<()> {
//! let lcd = LcdFile::open(std::path::Path::new("run.lcd"))?;
//! for scan in 1..=lcd.scan_count() {
//!     let s = lcd.spectrum(scan)?;
//!     let (mz, intensity) = &s.centroid;
//!     println!("scan={scan} rt={}s peaks={}", s.scan_time_ms / 1000.0, mz.len().min(intensity.len()));
//! }
//! # Ok(())
//! # }
//! ```

mod error;
pub mod lcd;

pub use error::{Error, Result};
pub use lcd::{Calibration, LcdFile, Polarity, QtofSpectrum};
