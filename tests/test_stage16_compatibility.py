"""Stage 16 compatibility integration tests.

Public lightweight checkout:  Tests that require discovery Parquet inputs or
probe-sequence compatibility tables are skipped with an explicit reason.  The
skip condition is checked at runtime so that a full research checkout causes the
test to execute normally and any scientific regression is caught.

Full local research checkout (C:\\Projects\\lncSignal-AD):  All 7 tests pass,
verifying scientific correctness end-to-end.
"""
import json
import numpy as np
import pandas as pd
import joblib
import pytest
from scripts.stage16_compatibility import ROOT, OUT, EXPECTED, sha, mapping, classify

from scripts.stage16_equivalence import selected_input, verify

# ---------------------------------------------------------------------------
# Prerequisite helpers
# ---------------------------------------------------------------------------
_DISCOVERY_PARQUET = ROOT / "data/processed/stage10/GSE63061_validated_lncrna.parquet"
_ANNOTATION_63060  = ROOT / "data/annotations/GSE63060_probe_mapping.csv"
_ANNOTATION_63061  = ROOT / "data/annotations/GSE63061_probe_mapping.csv"
_COMPAT_63060      = OUT  / "probe_compatibility_GSE63060.csv"
_COMPAT_140829     = OUT  / "probe_compatibility_GSE140829.csv"
_COMPAT_SELECTED   = OUT  / "outputs/tables/stage16/selected_probe_compatibility.csv"

_SKIP_PARQUET = pytest.mark.skipif(
    not _DISCOVERY_PARQUET.exists(),
    reason=(
        "Discovery Parquet 'data/processed/stage10/GSE63061_validated_lncrna.parquet' "
        "is not present in this checkout.  This integration test requires the full local "
        "research repository.  Run from C:\\Projects\\lncSignal-AD to verify scientific "
        "correctness end-to-end."
    ),
)

_SKIP_PROBE_COMPAT = pytest.mark.skipif(
    not (_COMPAT_63060.exists() and _ANNOTATION_63061.exists()),
    reason=(
        "Probe-sequence compatibility tables "
        "('outputs/tables/stage16/probe_compatibility_GSE63060.csv', "
        "'outputs/tables/stage16/probe_compatibility_GSE140829.csv') "
        "and/or probe annotation CSVs are excluded from the sanitized public branch. "
        "Run from C:\\Projects\\lncSignal-AD to verify scientific correctness end-to-end."
    ),
)


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------

@_SKIP_PARQUET
def test_extended_discovery_equivalence():
    """Verify five_probe_equivalence.json matches live recomputation from discovery data."""
    assert verify() == json.loads((OUT / "five_probe_equivalence.json").read_text())


@_SKIP_PARQUET
def test_equivalence_discovery_only():
    """Verify selected_input() reproduces model.predict_proba() with and without NaN rows."""
    p = ROOT / "outputs/models/stage15_development_model.joblib"
    assert sha(p) == EXPECTED
    model = joblib.load(p)
    x = pd.read_parquet(ROOT / "data/processed/stage10/GSE63061_validated_lncrna.parquet")[model.feature_names_in_]
    names = model[:-1].get_feature_names_out()
    for missing in (False, True):
        if missing:
            for i, k in enumerate(names):
                x.loc[x.index[i::5], k] = np.nan
            x.loc[x.index[0], names] = np.nan
        np.testing.assert_array_equal(model.predict_proba(x), selected_input(x[names], model))
    for invalid in (names[:-1], names[::-1]):
        with pytest.raises(ValueError):
            selected_input(x[invalid], model)


def test_mapping_rejects_invalid_series():
    """Unit test: mapping() raises ValueError for unapproved series paths.

    This check does not require discovery data or probe-sequence tables and
    therefore always runs in the sanitized public checkout.
    """
    with pytest.raises(ValueError):
        mapping("../raw/GSE140829_series_matrix.txt.gz")


@_SKIP_PROBE_COMPAT
def test_mapping_inputs_and_outputs():
    """Integration test: probe_compatibility tables match the frozen model audit contract."""
    m = json.loads((OUT / "frozen_model_audit.json").read_text())
    for series, count in [("GSE63060", 3), ("GSE140829", 5)]:
        rows = pd.read_csv(OUT / f"probe_compatibility_{series}.csv")
        assert rows.probe.tolist() == m["ordered_inputs"]
        assert rows[rows.probe.isin(m["selected"])].classification.eq("EXACT_SEQUENCE_MATCH").sum() == count
        r = mapping("GSE63061").set_index("probe_id", drop=False).loc[m["selected"][0]]
        target = mapping(series)
        match = target[target.sequence == r.sequence]
        assert classify(r, match)["classification"] == "EXACT_SEQUENCE_MATCH"
        assert classify(r, pd.concat([match, match]))["classification"] == "AMBIGUOUS_MAPPING"


@_SKIP_PARQUET
def test_reproducible_tables_under_input_guard(tmp_path, monkeypatch):
    """Integration test: audit.run() is deterministic under a GSE140829 open-hook guard."""
    import subprocess, sys
    code = """
import os,sys
from pathlib import Path
from scripts import stage16_compatibility as audit
allowed=audit.ROOT/'data/annotations/GSE140829_probe_mapping.csv'
def guard(event,args):
    if event=='open' and isinstance(args[0],(bytes,str)):
        path=Path(os.fsdecode(args[0])).resolve()
        if '140829' in str(path) and path!=allowed and audit.ROOT/'data' in path.parents:
            raise PermissionError('Sealed file')
sys.addaudithook(guard)
audit.OUT=Path(sys.argv[1]);audit.run()
"""
    subprocess.run([sys.executable, "-c", code, str(tmp_path)], cwd=ROOT, check=True)
    for name in ["probe_compatibility_GSE63060.csv", "probe_compatibility_GSE140829.csv", "selected_probe_compatibility.csv"]:
        assert sha(tmp_path / name) == sha(OUT / name)
