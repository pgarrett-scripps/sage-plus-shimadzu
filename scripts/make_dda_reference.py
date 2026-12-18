"""Write a compact per-scan reference from ProteoWizard msconvert output for one .lcd file.

Inputs are the two mzML files pwiz msconvert 3.0.26121 (ed8dc8a, docker image
proteowizard/pwiz-skyline-i-agree-to-the-vendor-licenses:3.0.26121-ed8dc8a) wrote for the
file: default settings (profile) and `--filter "peakPicking vendor msLevel=1-"` (centroid).
The full mzML is too large to commit; tests/dda_fixtures.rs compares the decoder with the
table this writes: one row per spectrum with its metadata as pwiz printed it, and the
SHA-256 (first 16 hex digits) of each array pair as pwiz stored it (m/z as 64-bit,
intensity as 32-bit little-endian floats).

Usage: python scripts/make_dda_reference.py PROFILE.mzML CENTROID.mzML OUT.tsv.gz
"""
import base64
import gzip
import hashlib
import re
import sys
import zlib

COLUMNS = [
    "scan", "ms_level", "polarity", "scan_start_time", "selected_ion_mz", "charge",
    "base_peak_mz", "base_peak_intensity", "total_ion_current", "window_lower",
    "window_upper", "profile_points", "profile_sha256", "centroid_points", "centroid_sha256",
]


def spectra(path):
    text = open(path, encoding="utf-8").read()
    pattern = r'<spectrum index="\d+" id="scan=(\d+)" defaultArrayLength="(\d+)">(.*?)</spectrum>'
    for m in re.finditer(pattern, text, re.S):
        yield int(m.group(1)), int(m.group(2)), m.group(3)


def param(body, name):
    m = re.search(r'name="' + re.escape(name) + r'" value="([^"]*)"', body)
    return m.group(1) if m else ""


def digest(body):
    h = hashlib.sha256()
    for a in re.finditer(r"<binaryDataArray [^>]*>(.*?)<binary>(.*?)</binary>", body, re.S):
        head, data = a.group(1), a.group(2)
        raw = base64.b64decode(data) if data else b""
        if "zlib compression" in head and raw:
            raw = zlib.decompress(raw)
        h.update(raw)
    return h.hexdigest()[:16]


def main(profile, centroid, out):
    cent = {scan: (n, digest(body)) for scan, n, body in spectra(centroid)}
    rows = ["\t".join(COLUMNS)]
    for scan, n, body in spectra(profile):
        polarity = "+" if "positive scan" in body else "-" if "negative scan" in body else ""
        cn, cd = cent[scan]
        rows.append("\t".join(str(x) for x in [
            scan, param(body, "ms level"), polarity, param(body, "scan start time"),
            param(body, "selected ion m/z"), param(body, "charge state"),
            param(body, "base peak m/z"), param(body, "base peak intensity"),
            param(body, "total ion current"), param(body, "scan window lower limit"),
            param(body, "scan window upper limit"), n, digest(body), cn, cd,
        ]))
    with open(out, "wb") as f:
        # mtime 0 and no file name: the output depends on the input only
        with gzip.GzipFile(filename="", mode="wb", fileobj=f, mtime=0, compresslevel=9) as g:
            g.write(("\n".join(rows) + "\n").encode())


if __name__ == "__main__":
    main(*sys.argv[1:4])
