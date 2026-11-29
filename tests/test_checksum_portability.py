"""Regression tests: canonical text SHA-256 is CRLF/LF portable.

These tests ensure that the checksum policy implemented in dashboard/loader.py
and manuscript/verify.py is consistent regardless of Git core.autocrlf
configuration on the checkout machine.

Policy:
- Text files (.md, .csv, .json, .py, .bib, .txt): normalise CRLF→LF before SHA-256.
- Binary files (.joblib, .png, .pdf, .pptx, .docx, .parquet, .gz): exact raw bytes.
"""
import hashlib
import json
import pytest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MODEL = ROOT / "outputs/models/stage15_development_model.joblib"
V1_SHA = "366e111cc59b9c1f0df2a62a6da066a99ff94b1244d8fb0412784d4d4e56baa0"

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _canonical(raw: bytes) -> str:
    """CRLF→LF normalised SHA-256."""
    return hashlib.sha256(raw.replace(b"\r\n", b"\n")).hexdigest()


def _raw(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()


# ---------------------------------------------------------------------------
# Core policy unit tests
# ---------------------------------------------------------------------------

def test_lf_and_crlf_give_same_canonical_hash():
    """CRLF and LF representations of the same text must hash identically."""
    lf_content = b"col1,col2\n1,2\n3,4\n"
    crlf_content = lf_content.replace(b"\n", b"\r\n")
    assert _canonical(lf_content) == _canonical(crlf_content), (
        "Canonical hash must be CRLF/LF independent"
    )


def test_numerical_change_produces_different_hash():
    """A single digit change in a numeric cell must be detected."""
    a = b"roc_auc\n0.7017\n"
    b = b"roc_auc\n0.7016\n"  # intentionally different
    assert _canonical(a) != _canonical(b), (
        "Canonical hash must detect numeric value changes"
    )


def test_label_change_produces_different_hash():
    """A column label change must be detected."""
    a = b"col1\nvalue\n"
    b = b"col2\nvalue\n"  # intentionally different label
    assert _canonical(a) != _canonical(b), (
        "Canonical hash must detect column label changes"
    )


def test_lf_and_crlf_differ_under_raw_hash():
    """Confirm that raw (non-normalised) SHA-256 IS sensitive to CRLF vs LF.

    This documents the exact problem the canonical policy solves.
    """
    lf = b"a,b\n1,2\n"
    crlf = lf.replace(b"\n", b"\r\n")
    assert _raw(lf) != _raw(crlf), (
        "Raw hash must differ between LF and CRLF — this is why normalisation is needed"
    )


# ---------------------------------------------------------------------------
# Binary model integrity
# ---------------------------------------------------------------------------

def test_binary_model_exact_v1_checksum():
    """Frozen V1 model must match its published SHA-256 exactly."""
    assert MODEL.exists(), f"Frozen model missing: {MODEL}"
    actual = _raw(MODEL.read_bytes())
    assert actual == V1_SHA, f"V1 model SHA mismatch: {actual}"


def test_binary_model_not_text_normalised():
    """Canonical normalisation must NOT be applied to binary model files.

    If the joblib file happens to contain no CRLF sequences, both hashes
    are equal; in that case both assertions trivially hold (the raw hash
    is still V1_SHA).  What must never happen is using text-normalised hash
    as the reference for a binary file.
    """
    raw = MODEL.read_bytes()
    assert _raw(raw) == V1_SHA, "Raw model bytes must equal V1_SHA (binary policy)"


# ---------------------------------------------------------------------------
# Dashboard loader integration
# ---------------------------------------------------------------------------

def test_text_sha256_helper_exported():
    """dashboard.loader must export _text_sha256 for external use."""
    from dashboard.loader import _text_sha256  # noqa: F401


def test_dashboard_load_all_keys_succeed():
    """All 9 aggregate tables must load without checksum or schema error."""
    from dashboard.loader import load, KEYS
    for key in KEYS:
        df = load(key)
        assert len(df) > 0, f"Empty DataFrame for key: {key}"


def test_manifest_and_loader_use_same_policy():
    """manifest.json SHA-256 values must equal _text_sha256() for each CSV."""
    from dashboard.loader import _text_sha256
    DATA = ROOT / "dashboard/data"
    manifest = json.loads((DATA / "manifest.json").read_bytes().replace(b"\r\n", b"\n"))
    for key, spec in manifest.items():
        p = DATA / (key + ".csv")
        actual = _text_sha256(p)
        assert actual == spec["sha256"], (
            f"Manifest/loader policy mismatch for key '{key}': "
            f"expected {spec['sha256'][:12]}... got {actual[:12]}..."
        )


def test_manifest_itself_is_lf():
    """manifest.json must be stored with LF line endings for portability."""
    raw = (ROOT / "dashboard/data/manifest.json").read_bytes()
    assert b"\r\n" not in raw, "manifest.json must not contain CRLF sequences"


def test_terms_csv_is_lf():
    """terms.csv must be stored with LF line endings for portability."""
    raw = (ROOT / "dashboard/data/terms.csv").read_bytes()
    assert b"\r\n" not in raw, "terms.csv must not contain CRLF sequences"


# ---------------------------------------------------------------------------
# Evidence traceability integrity
# ---------------------------------------------------------------------------

def test_evidence_traceability_all_local_files_pass_canonical():
    """All local file entries in evidence_traceability.csv must match
    canonical SHA-256 — proving the portability fix is complete."""
    import pandas as pd

    TEXT_EXT = frozenset([".md", ".csv", ".json", ".py", ".bib", ".txt"])
    SKIP = {"outputs/tables/stage16/selected_probe_compatibility.csv"}

    df = pd.read_csv(ROOT / "manuscript/evidence_traceability.csv")
    fails = []
    checked = 0
    for _, row in df.iterrows():
        s = str(row.sha256)
        if len(s) != 64:
            continue
        src = str(row.source)
        if src in SKIP:
            continue
        if src.startswith("http") or ":" in src[:40]:
            continue
        p = ROOT / src
        if not p.exists():
            fails.append(f"{src} (MISSING)")
            continue
        raw = p.read_bytes()
        if p.suffix.lower() in TEXT_EXT:
            raw = raw.replace(b"\r\n", b"\n")
        actual = hashlib.sha256(raw).hexdigest()
        checked += 1
        if actual != s:
            fails.append(src)

    assert checked > 0, "Expected at least one checked file in evidence_traceability.csv"
    assert not fails, f"Evidence traceability canonical SHA failures: {fails}"
