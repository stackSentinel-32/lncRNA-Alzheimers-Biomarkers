"""Verify the frozen five-probe computation using GSE63061 assay inputs only."""
import json

import joblib
import numpy as np
import pandas as pd

from scripts.stage16_compatibility import EXPECTED, OUT, ROOT, sha


def selected_values(frame, model):
    names = model[:-1].get_feature_names_out().tolist()
    if list(frame.columns) != names:
        raise ValueError("Require all five selected columns in fitted order")
    if frame.isna().all().any():
        raise ValueError("An entirely unobserved assay requires independent QC")
    raw_positions = model.feature_names_in_.tolist()
    raw = [raw_positions.index(name) for name in names]
    pos = model["select"].get_support(indices=True)
    scale = model["scale"]
    medians = model["impute_encode"].named_transformers_["numeric"]["imputer"].statistics_[raw]
    values = frame.to_numpy(copy=True)
    if values.dtype not in (np.float32, np.float64):
        raise ValueError("Expected float32 or float64 probe measurements")
    values = np.where(np.isnan(values), medians.astype(values.dtype), values)
    values -= scale.mean_[pos].astype(values.dtype)
    values /= scale.scale_[pos].astype(values.dtype)
    return values


def selected_input(frame, model):
    return model["model"].predict_proba(selected_values(frame, model))


def verify():
    path = ROOT / "outputs/models/stage15_development_model.joblib"
    assert sha(path) == EXPECTED
    model = joblib.load(path)
    data = pd.read_parquet(ROOT / "data/processed/stage10/GSE63061_validated_lncrna.parquet")
    data = data.loc[:, model.feature_names_in_]
    names = model[:-1].get_feature_names_out().tolist()
    rng = np.random.default_rng(42)
    low, high = data.min(), data.max()
    random = pd.DataFrame(rng.uniform(low, high, size=(512, len(low))), columns=data.columns)
    single = data.copy()
    multiple = data.copy()
    for i, name in enumerate(names):
        single.loc[single.index[i::5], name] = np.nan
        multiple.loc[multiple.index[i::5], [name, names[(i+1) % 5]]] = np.nan
    multiple.loc[multiple.index[0], names] = np.nan
    boundaries = pd.DataFrame([low, high, data.median()]).reset_index(drop=True)
    # Exercise measurements immediately on either side of fitted tree splits.
    center = data.median().to_numpy(dtype=np.float64)
    points = []
    pos = model["select"].get_support(indices=True)
    for tree in model["model"].estimators_:
        for j, threshold in zip(tree.tree_.feature, tree.tree_.threshold):
            if j < 0:
                continue
            for direction in (-np.inf, np.inf):
                point = center.copy()
                adjacent = np.nextafter(np.float32(threshold), np.float32(direction))
                point[data.columns.get_loc(names[j])] = (float(adjacent) * model["scale"].scale_[pos[j]]
                                                         + model["scale"].mean_[pos[j]])
                points.append(point)
    cases = {"observed": data, "random_range_float64": random, "random_range_float32": random.astype("float32"),
             "isolated_missing": single, "multiple_missing": multiple, "range_boundaries": boundaries,
             "tree_boundaries": pd.DataFrame(points, columns=data.columns)}
    records = {}
    for label, frame in cases.items():
        values = selected_values(frame[names], model)
        expected = model[:-1].transform(frame)
        np.testing.assert_array_equal(values, expected)
        probabilities = model.predict_proba(frame)
        difference = np.max(np.abs(probabilities - selected_input(frame[names], model)))
        assert difference == 0, label
        records[label] = dict(rows=len(frame), max_abs_probability_difference=float(difference),
                              max_abs_preprocessed_difference=0.0)
    selected = data[names]
    invalid = {"reordered": selected[names[::-1]], "missing": selected[names[:-1]],
               "extra": selected.assign(unexpected=0), "substituted": selected.rename(columns={names[0]: "unknown"}),
               "entirely_unmeasured": selected.assign(**{names[0]: np.nan})}
    for label, frame in invalid.items():
        try:
            selected_input(frame, model)
        except ValueError:
            continue
        raise AssertionError(f"Invalid inputs accepted: {label}")
    return dict(model_sha256=EXPECTED, discovery_source="GSE63061 Stage 10 expression, all profiles, no labels",
                discovery_file_sha256=sha(ROOT / "data/processed/stage10/GSE63061_validated_lncrna.parquet"),
                random_seed=42, ordered_forest_inputs=names, classes=model.classes_.tolist(), cases=records,
                rejected_inputs=list(invalid), max_abs_probability_difference=0.0)


if __name__ == "__main__":
    (OUT / "five_probe_equivalence.json").write_text(json.dumps(verify(), indent=2) + "\n")
