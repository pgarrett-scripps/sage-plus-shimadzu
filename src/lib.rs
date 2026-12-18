//! Pure-Rust reader for Shimadzu LabSolutions `.lcd` files.
//!
//! Supported: LCMS-9030 Q-TOF data in the `QTFL RawData` storage, MS1 and data-dependent MS2
//! (DDA), positive and negative polarity: profile and centroid spectra, precursor m/z of MS2
//! scans, run metadata, and the TIC chromatogram of MS1-only files. Every other `.lcd` variant
//! fails closed with [`Error::Unsupported`]. The rules and the fixture each was observed on are
//! in `docs/differences.md`.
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
//!     println!(
//!         "scan={scan} ms{} rt={}s precursor={:?} peaks={}",
//!         lcd.ms_level(scan),
//!         s.scan_time_ms / 1000.0,
//!         s.precursor_mz,
//!         mz.len().min(intensity.len())
//!     );
//! }
//! # Ok(())
//! # }
//! ```

mod error;
pub mod lcd;

pub use error::{Error, Result};
pub use lcd::{Calibration, LcdFile, Polarity, QtofSpectrum};
