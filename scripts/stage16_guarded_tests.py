"""Run repository tests under the Stage 16A outcome-blind input policy."""
import os
import sys
from pathlib import Path

import pytest


class HoldoutGuard:
    def pytest_runtest_setup(self, item):
        # Arrow may open local Parquet in native code outside Python audit hooks.
        native = ("test_actual_microarray_float", "test_actual_parquet_features_on_rows",
                  "test_real_blood_projection")
        if "GSE140829" in item.name and item.name.startswith(native):
            pytest.skip("Sealed target expression (native Parquet reader)")


def protect(event, args):
    if event != "open" or not isinstance(args[0], (str, bytes)):
        return
    value = os.fsdecode(args[0])
    if "140829" not in value:
        return
    path = Path(value).resolve()
    if "data" in [part.lower() for part in path.parts] and path != ALLOWED:
        pytest.skip(f"Stage 16A input policy: {path.name}")


if __name__ == "__main__":
    ALLOWED = Path(__file__).resolve().parents[1] / "data/annotations/GSE140829_probe_mapping.csv"
    sys.addaudithook(protect)
    sys.exit(pytest.main(["tests", "-q", "--tb=short", "-r", "s", *sys.argv[1:]], plugins=[HoldoutGuard()]))
