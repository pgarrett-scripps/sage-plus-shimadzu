"""Fetch the public ProteoWizard Shimadzu fixtures at an immutable revision, SHA-256 checked."""
import hashlib
import json
import urllib.parse
import urllib.request
from pathlib import Path

root = Path(__file__).resolve().parent.parent
manifest = json.loads((root / "scripts/public-fixtures.json").read_text(encoding="utf-8"))
destination = root / "corpus/public"
destination.mkdir(parents=True, exist_ok=True)
base = (
    "https://raw.githubusercontent.com/ProteoWizard/pwiz/"
    + manifest["revision"]
    + "/pwiz/data/vendor_readers/Shimadzu/Reader_Shimadzu_Test.data/"
)
for name, expected in manifest["files"].items():
    path = destination / name
    if path.exists() and hashlib.sha256(path.read_bytes()).hexdigest() == expected:
        continue
    with urllib.request.urlopen(base + urllib.parse.quote(name), timeout=60) as response:
        data = response.read()
    if hashlib.sha256(data).hexdigest() != expected:
        raise RuntimeError(f"Fixture digest mismatch: {name}")
    path.write_bytes(data)
    print(f"Verified {name!a}")
