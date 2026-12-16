# reader-shimadzu

Shimadzu LabSolutions `.lcd` input (`crates/reader-shimadzu`, package `msc-reader-shimadzu`).

pwiz reads `.lcd` files through Shimadzu's Windows SDK. The pwiz glue (`Reader_Shimadzu`,
`SpectrumList_Shimadzu`, `ChromatogramList_Shimadzu`, `Reader_Shimadzu_Detail`) is ported line by line.
The SDK is replaced by `crate::lcd`, a clean-room decoder written from the fixture's data streams next to the
oracle's output. No vendor binary, SDK, DLL or vendor API source was opened, and no code was taken from
another reader. The OLE2 container is read with the `cfb` crate (MIT, crates.io).

## Decoder choice

| Decoder | Result on `pwiz-shimadzu-qtof-neg` | Verdict |
| --- | --- | --- |
| OpenSZRaw 0.4.0 (`openszraw`, Apache-2.0) | Decodes `QTFL RawData/Centroid Data` only, no profile. Reads the stored TOF flight time as m/z and the raw intensity unscaled. Scan 1, peak 3: m/z 529.496444447541, intensity 103848. The oracle (`peakPicking vendor`) gives 126.9055 and 6577. | Not usable. Upstream defect, see below. |
| OpenReadout 0.4.0 (`openreadout-chrom`, MIT OR Apache-2.0) | Refuses LCMS-9030 Q-TOF spectra by design: "full-scan or product-ion-scan records are listed ... but their spectra are not read (exit 6)". | Not usable. |
| `crate::lcd` (this crate) | Profile and centroid arrays, TIC and metadata match the oracle bit for bit (below). | Used, gated to the verified conditions. |

## Parity

| Fixture | Cell | Tier | msdiff |
| --- | --- | --- | --- |
| pwiz-shimadzu-qtof-neg | default | A | agrees |
| pwiz-shimadzu-qtof-neg | 32-zlib-noindex | A | agrees |

Tier B differs only in `encodedLength`: the writer's zlib output, not this reader. The decoded m/z and
intensity arrays are bit-identical to the oracle (127,530 points). Measured 2026-12-16.

Extra checks in `crates/reader-shimadzu/tests/reference.rs`:

- pwiz `Reader_Shimadzu_Test.data` references: `10nmol_Negative_MS_ID_ON_055.mzML` (profile spectra and TIC)
  and `-centroid.mzML` (vendor centroiding). Both match.
- An extra oracle cell, `--filter "peakPicking vendor msLevel=1-"`, kept out of the committed manifest. It was
  produced with `parity oracle --manifest <copy with a shimadzu-extra cellset>`, and the test reads it from the
  oracle cache when present. All 150 centroided spectra are bit-identical, 64-bit m/z included.

## Reconstructed vendor behaviour (all observed on `10nmol_Negative_MS_ID_ON_055.lcd`)

Every rule below was observed on the fixture against the oracle's output. Streams live in the OLE2 storage
`QTFL RawData` unless another path is given. All integers are little-endian.

- **Scan index.** `Profile Index` and `Centroid Index` hold one 24-byte record per scan: u64 offset, u32 scan
  index, u32, u32 scan index, u32 event (always 1). `Retention Time` holds 12-byte records: rt in ms, scan
  number, scan number. Native ids are `scan=N`, one per record. Scan start time is rt/1000 s. All 150 match.
- **Scan header.** 64 bytes in front of each scan in `Profile Data` and `Centroid Data`:
  - 0x00: scan number.
  - 0x08: base peak x. In centroid records this is the raw time; in profile records it is the bin.
  - 0x10: base peak raw intensity. 0x14: scan index.
  - 0x18: payload size.
  - 0x1C: four u16 codes, (1, 1, 2, 1) for profile and (1, 1, 2, 0) for centroid.
  - 0x24: value width (profile 3, centroid 4).
  - 0x28 and 0x2C: window bins.
  - 0x30 and 0x34: profile stream start and end, in blocks of 512 bins.
- **m/z calibration.** sqrt(m/z) = a + b·t is the unweighted least-squares line through the calibrant points
  (field 20: {10: m/z·1e9, 20: t·1e12}) of the **third** negative-mode table: field 20 of
  `LCMSQTOF Tuning/TOF Calibration Table`, which has 3 tables per polarity. Centroid t = raw u64 / 1e12. Profile
  bin k has t = k·2^32 / 1e12. The vendor reports m/z as `round(m/z·1e4)·1e-4`, which is bit-identical to the
  oracle. Tables 1 and 2 miss the oracle by up to 2.6e-5 and 1.3e-2 relative. The SDK's way of choosing the
  third table is not known.
- **Intensity.** Reported intensity = round(raw · 100 / D), where D = field 140 of the single scan event in
  `Mass Parameters` (1579 here; the stream is a 64-byte `CQTFLParameters` header, then the same
  wire format). Ties cannot occur because D is odd. Every centroid and profile value matches.
- **Profile data.** After a 1360-byte prefix (not interpreted), 24-bit tokens run from bin `start·512` to
  `end·512`:
  - A token with bit 23 set skips (value & 0x7FFFFF) + 1 bins.
  - Any other token v is followed by v + 1 intensities for consecutive bins.
  - The stream ends exactly at the end bin. 0 to 3 zero bytes of padding follow.
  - The raw sum equals `Profile TIC` in all 150 scans, and the reader checks this on every scan.

  The reported profile is:
  - the window start (m/z from `Mass Parameters` field 80 / 1e9, intensity 0);
  - each run with one zero point before and after it (no zero between runs that touch: 189 cases);
  - the window end (field 90).
- **Centroid data.** N u64 raw times, then N u32 raw intensities.
- **Base peak and TIC.**
  - Base peak m/z and intensity come from the centroid header base peak (0x08, 0x10), calibrated and scaled.
  - TIC = the sum of the scaled centroid intensities.
  - These values are the same in profile and centroid mode.
  - The reader checks that the header base peak is the most intense centroid.
- **TIC chromatogram.** `Centroid SumTIC` (u64 100, then 16-byte records: rt ms, scan, u64 TIC) is smoothed
  with weights (1 2 3 2 1)/9. The ends are repeated, the sum is accumulated in f64 from the earliest point, and
  the result is floored. The f64 rounding matters: 8 of the 9 sums that are exact multiples of 9 floor to one
  less, as the oracle's do. Times are in seconds. All 150 points match.
- **Metadata.**
  - The system name is the first `<IN>` element of `GUMM_Information/GUMMSubStg/SystemInformation` (UTF-16LE
    XML). Here it is `LCMS`, which maps to `Shimadzu Scientific Instruments instrument model`, as in the oracle.
  - Run startTimeStamp is the `dwLowDateTime`/`dwHighDateTime` FILETIME of `File Property`, written as its
    wall-clock value truncated to seconds with `Z`: 2017-11-20T10:21:42Z.
  - Polarity is negative and the MS level is 1 (codes above, `DDA` stream empty).

## Differences from pwiz

- **startTimeStamp time zone.** pwiz passes `adjustUnknownTimeZonesToHostTimeZone` to the SDK. The oracle ran on
  a UTC host, where the stored wall-clock time is written unchanged. The clone always writes it unchanged, so
  on a non-UTC host pwiz may write a different instant.
- **Missing TIC.** pwiz silently omits the TIC when the SDK cannot give one. The clone fails instead when it
  cannot verify the TIC (see below), so a missing TIC never looks like the vendor case.

## Fail-closed list (Error::Unsupported, with the reason)

- `.lcd` without `QTFL RawData`:
  - IT-TOF (`TTFL Raw Data`);
  - GC-MS;
  - triple-quadrupole SRM and single-quadrupole files (for example the pwiz `20140312_六mix_column_1 (scheduled)
    一个试.lcd`, whose 144 SRM chromatograms are therefore not produced);
  - PDA-only files.
- Data-dependent MS/MS (a non-empty `DDA` stream), so no MS2 spectra and no precursors.
- More than one scan event, or an index record with event ≠ 1.
- Scan header codes other than (1, 1, 2, 1/0): other segments, events, MS levels and positive polarity.
- Profile value width ≠ 3, or centroid intensity width ≠ 4.
- A number of negative-mode calibration tables other than 3, or fewer than 2 calibrant points.
- An even intensity divisor D: raw·100/D could then end in exactly .5, and the vendor's rounding of ties is
  unknown.
- Within a scan, each of these was never observed:
  - a scan with no centroid peaks or no profile runs;
  - a profile run touching the window edge;
  - two runs separated by exactly one empty bin;
  - a raw intensity that rounds to 0.
- TIC when `Mass Data Load Format/Profile Load Parameter` differs from the fixture's bytes. It probably holds
  the chromatogram smoothing settings, so the smoothing would be unknown.
- TIC with `globalChromatogramsAreMs1Only`. msconvert cannot set this option (it is API-only), so the oracle
  cannot run it. pwiz's reference for it was written by 3.0.25282 and has a different time axis: minutes, 0.02
  per 200 ms scan.
- No system name in `SystemInformation`.

Each of these needs a fixture with oracle output to be verified. `peakPicking vendor` is exposed as
`SpectrumListShimadzu::spectrum_centroided` (the same entry point as Thermo). The peak picker in
`crates/filters` does not yet downcast to it.

## Upstream defects (for the coordinator to file)

- **OpenSZRaw 0.4.0.** On `pwiz-shimadzu-qtof-neg`, the centroid m/z is the raw TOF time / 1e12, not m/z. The
  file's calibration is (a + b·t)², from `LCMSQTOF Tuning/TOF Calibration Table`. Intensities are raw counts
  where the vendor reports raw·100/D (`Mass Parameters` field 140). Scan 1 (`scan=1`), peak 3:
  - OpenSZRaw: m/z 529.496444447541, intensity 103848;
  - oracle: m/z 126.9055, intensity 6577.

  This matches its own README ("QTOF m/z values are wrong") and gives the cause. OpenSZRaw also has no
  decoder for `QTFL RawData/Profile Data`; the token format above would add one.
