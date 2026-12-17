# Changelog

All notable changes to sage-plus-shimadzu are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## Unreleased

- Import the clean-room Shimadzu LabSolutions `.lcd` decoder from msconvert-rs
  (`crates/reader-shimadzu/src/lcd.rs` at 94b5184) with its history, as a standalone crate
  with its own `Error` type in place of msconvert-rs's `msc_io::Error`.
- Fixture tests against ProteoWizard's reference mzML for its Shimadzu test data: profile
  and centroid arrays, TIC and scan metadata bit for bit; the triple-quadrupole SRM file
  fails closed.
