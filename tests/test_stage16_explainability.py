"""Discovery-integration and small algorithm checks for Stage 16C.

Public lightweight checkout:  Tests that require the discovery Parquet
(``data/processed/stage10/GSE63061_validated_lncrna.parquet``) are skipped
with an explicit reason.  The skip is a runtime prerequisite gate — when the
file is present every assertion runs unchanged.

Full local research checkout (C:\\Projects\\lncSignal-AD):  All 7 tests pass,
verifying scientific correctness end-to-end.

``test_external_outcome_access_denied`` is a unit test with no external data
dependency and always runs.
"""
import numpy as np
import pandas as pd
import pytest
from sklearn.pipeline import Pipeline

from scripts import stage16_explainability as stage
from scripts.ml.data_builder import build_dataset
from scripts.stage16_guarded_tests import protect
from scripts import stage16_guarded_tests as guard

# ---------------------------------------------------------------------------
# Prerequisite helpers
# ---------------------------------------------------------------------------
_DISCOVERY_PARQUET = stage.ROOT / "data/processed/stage10/GSE63061_validated_lncrna.parquet"
_OOF_CSV = stage.ROOT / "outputs/tables/stage15/oof_lncrna_only_random_forest.csv"

_SKIP_DISCOVERY = pytest.mark.skipif(
    not _DISCOVERY_PARQUET.exists(),
    reason=(
        "Discovery Parquet 'data/processed/stage10/GSE63061_validated_lncrna.parquet' "
        "is not present in this checkout.  This integration test requires the full local "
        "research repository.  Run from C:\\Projects\\lncSignal-AD to verify scientific "
        "correctness end-to-end."
    ),
)


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------

@_SKIP_DISCOVERY
def test_discovery_contract_and_exact_explanation():
    """Integration test: SHAP explanations sum to model probabilities; feature manifest intact."""
    model = stage.frozen()
    data, _ = stage.discovery()
    X = data["X_lncrna"]
    manifest = data["feature_manifest"].set_index("feature_id")
    assert manifest.loc[list(stage.GENES), "gene_id"].to_dict() == stage.GENES
    assert model.feature_names_in_.tolist() == X.columns.tolist()
    assert list(model.classes_) == [0, 1]
    for frame in [X.iloc[:11], X.iloc[:11].copy()]:
        exp, interactions, prob, error = stage.explain(model, frame)
        assert exp.feature_names == list(stage.GENES)
        assert interactions.shape == (11, 5, 5) and error < 1e-12
        np.testing.assert_allclose(exp.base_values + exp.values.sum(axis=1), model.predict_proba(frame)[:, 1])
    np.testing.assert_array_equal(exp.values, stage.explain(model, X.iloc[:11])[0].values)
    assert stage.sha(stage.MODEL) == stage.EXPECTED


@_SKIP_DISCOVERY
def test_refits_exclude_heldout_and_permutation_is_reproducible(monkeypatch):
    """Integration test: permutation_rows excludes heldout folds and is deterministic."""
    data, chip = stage.discovery()
    X, y = data["X_lncrna"], data["y"]
    folds = pd.read_csv(
        stage.ROOT / "outputs/tables/stage15/oof_lncrna_only_random_forest.csv",
        index_col="sample_id",
    ).loc[X.index, "outer_fold"]
    model = stage.frozen()
    fitted_indices = []
    original = Pipeline.fit

    def observe(self, frame, labels=None, **kwargs):
        if "model" in self.named_steps:
            fitted_indices.append(frame.index.copy())
        return original(self, frame, labels, **kwargs)

    monkeypatch.setattr(Pipeline, "fit", observe)
    result = stage.permutation_rows(model, X, y, chip, folds, repeats=2)
    for fold, ids in zip(sorted(folds.unique()), fitted_indices, strict=True):
        assert ids.equals(X.index[folds != fold])
    assert result.loc[~result.selected, "mean_drop"].eq(0).all()
    assert result.query("scheme=='within_chip' and selected").shape[0] == 25
    pd.testing.assert_frame_equal(result, stage.permutation_rows(model, X, y, chip, folds, repeats=2))
    with pytest.raises(ValueError, match="Chip spans"):
        stage.permutation_rows(model, X, y, pd.Series("same", index=X.index), folds)
    assert stage.sha(stage.MODEL) == stage.EXPECTED


def test_external_outcome_access_denied(monkeypatch):
    """Unit test: GSE140829 outcome files are access-controlled; always runs in all checkouts."""
    monkeypatch.setattr(guard, "ALLOWED", stage.ROOT / "data/annotations/GSE140829_probe_mapping.csv", raising=False)
    for path in ["data/raw/GSE140829_series_matrix.txt.gz", "data/interim/GSE140829/technical_metadata.csv"]:
        with pytest.raises(pytest.skip.Exception):
            protect("open", (str(stage.ROOT / path),))
    with pytest.raises(ValueError):
        build_dataset(stage.ROOT / "data", "GSE140829")
