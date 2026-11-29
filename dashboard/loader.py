"""Read only the release's enumerated aggregate tables."""
from pathlib import Path
import hashlib
import json
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "dashboard/data"
KEYS = frozenset("cohorts panel models network de terms curves metrics ranges".split())

# Text extensions whose SHA-256 is normalised CRLF→LF for portability.
_TEXT_EXTS = frozenset([".md", ".csv", ".json", ".py", ".bib", ".txt"])


def _text_sha256(path: Path) -> str:
    """Canonical text SHA-256: normalise CRLF→LF before hashing.

    Binary files are never text-normalised; callers must use
    ``hashlib.sha256(path.read_bytes()).hexdigest()`` for those.
    """
    raw = path.read_bytes()
    if path.suffix.lower() in _TEXT_EXTS:
        raw = raw.replace(b"\r\n", b"\n")
    return hashlib.sha256(raw).hexdigest()


def load(key):
    if key not in KEYS:
        raise ValueError("Unknown aggregate table")
    spec = json.loads((DATA / "manifest.json").read_text())[key]
    path = DATA / (key + ".csv")
    if _text_sha256(path) != spec["sha256"]:
        raise ValueError("Aggregate checksum mismatch")
    table = pd.read_csv(path)
    if list(table.columns) != spec["columns"]:
        raise ValueError("Aggregate schema mismatch")
    return table
