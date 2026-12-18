"""Fetch the public Shimadzu fixtures, SHA-256 checked: ProteoWizard test data at an immutable
revision, and MetaboLights MTBLS13204 DDA runs (CC0) by URL."""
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
downloads = [(name, base + urllib.parse.quote(name), sha) for name, sha in manifest["files"].items()]
downloads += [(name, spec["url"], spec["sha256"]) for name, spec in manifest.get("urls", {}).items()]
for name, url, expected in downloads:
    path = destination / name
    if path.exists() and hashlib.sha256(path.read_bytes()).hexdigest() == expected:
        continue
    with urllib.request.urlopen(url, timeout=300) as response:
        data = response.read()
    if hashlib.sha256(data).hexdigest() != expected:
        raise RuntimeError(f"Fixture digest mismatch: {name}")
    path.write_bytes(data)
    print(f"Verified {name!a}")
