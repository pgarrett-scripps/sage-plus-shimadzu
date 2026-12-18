# Changelog

All notable changes to sage-plus-shimadzu are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## Unreleased

- Import the clean-room Shimadzu LabSolutions `.lcd` decoder from msconvert-rs
  (`crates/reader-shimadzu/src/lcd.rs` at 94b5184) with its history, as a standalone crate
  with its own `Error` type in place of msconvert-rs's `msc_io::Error`.
- Data-dependent MS/MS (DDA) and positive polarity: multiple scan events, MS2 spectra with
  precursor m/z (`QtofSpectrum::precursor_mz`), post-acquisition mass correction, centroid
  intensity widths 1/2/4, repeat tokens in profile data, empty scans. Verified on every scan of
  two public LCMS-9030 DDA runs (MetaboLights MTBLS13204) against pwiz msconvert. Precursor
  charge is not reported. The TIC of files with MS2 scans fails closed.
- Fixture tests against ProteoWizard's reference mzML for its Shimadzu test data: profile
  and centroid arrays, TIC and scan metadata bit for bit; the triple-quadrupole SRM file
  fails closed.
