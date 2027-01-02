"""Check the pinned upstream archive, SHA-256 inventory, and CRAN MD5s."""
from pathlib import Path
import hashlib
import json
import re

root = Path(__file__).resolve().parents[2]
manifest = json.loads((root/"upstream/MANIFEST.json").read_text())
for relative, expected in manifest["files"].items():
    path = root/"upstream"/relative
    assert hashlib.sha256(path.read_bytes()).hexdigest() == expected, relative
source = root/"upstream/Matching"
for line in (source/"MD5").read_text().splitlines():
    match = re.fullmatch(r'([0-9a-f]{32})\s+\*(.+)', line)
    assert match, line
    expected, relative = match.groups()
    assert hashlib.md5((source/relative).read_bytes()).hexdigest() == expected, relative
print("Verified", len(manifest["files"]), "upstream files/archive against SHA-256 and CRAN MD5s")
