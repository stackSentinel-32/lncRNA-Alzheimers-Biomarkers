# Verification on Windows

Start with [installation](INSTALLATION.md) and [approved data](DATA_ACQUISITION.md). From the project root:

## Public sanitized checkout checks (self-contained)

These checks run in the sanitized branch without raw GEO files, excluded probe-sequence tables, or local-only Stage 15 experimental branches:

~~~powershell
.\.venv\Scripts\python.exe -m pytest tests/test_dashboard.py tests/test_stage16_compatibility.py tests/test_stage16_explainability.py -q
.\.venv\Scripts\python.exe -m scripts.stage18_verify
.\.venv\Scripts\python.exe manuscript/verify.py
.\.venv\Scripts\python.exe -m compileall app.py dashboard scripts tests -q
.\.venv\Scripts\python.exe -m pip check
~~~

In the sanitized public checkout, Stage 16 unit tests (`test_mapping_rejects_invalid_series` and `test_external_outcome_access_denied`) run and pass while the six data-dependent Stage 16 integration tests report explicit prerequisite skips because `data/processed/stage10/GSE63061_validated_lncrna.parquet` and excluded probe-compatibility tables are absent; all Stage 16 tests execute and pass in the full local research checkout. Earlier Stage 10–12 integrity tests (`tests/test_paths.py`, `tests/test_stage10_integrity.py`, `tests/test_stage11_integrity.py`, `tests/test_stage12_coexpression.py`) also require local raw/processed GEO and GENCODE inputs absent from this sanitized branch.

## Full local research reproduction (local research checkout only)

Re-running the full guarded Stage 08–16 pipeline (`scripts/stage16_guarded_tests.py`, `scripts/stage16_compatibility.py`, `scripts/stage16_explainability.py`, or Stage 12 all-pairs ~1.74 GB co-expression reconstruction) requires the unredacted local research checkout, downloaded GEO/GENCODE inputs, and local Stage 15 experimental branches (`0e6a8af`, `743a998`, `a87a1fc`), which are intentionally excluded from this branch.

~~~powershell
$env:LNCSIGNAL_INPUT_ROOT=(Get-Location).Path
$env:STAGE13_VERIFY_ROOT=(Get-Location).Path
.\.venv\Scripts\python.exe -m scripts.stage16_guarded_tests
~~~

The release was exercised on Windows; other platforms and minimum RAM are unverified.
