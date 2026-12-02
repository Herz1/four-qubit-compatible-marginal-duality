"""Validate serialized public evidence; no claim of proving universal theorems."""
import json
from pathlib import Path
root=Path(__file__).resolve().parents[1]
for folder in ("data","sources","audit"):
    for path in sorted((root/folder).glob("*.json")):
        json.loads(path.read_text(encoding="utf8"))
        print("VALID",path.relative_to(root))
