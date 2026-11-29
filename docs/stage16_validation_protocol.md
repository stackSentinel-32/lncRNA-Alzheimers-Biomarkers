# Stage 16B | Prospective protocol pending approval

**Blocked.** No accessible cohort currently satisfies all gates. No external score, calibration fit or diagnostic comparison is authorized. This protocol describes what a separate, explicitly approved evaluation would require.

1. An independent steward must document the search-snippet exposure and determine whether a new blinded analysis team, a new independent cohort, or another remedy is necessary. Keep analysts away from mixed metadata, GEO sample titles and linkage tables carrying diagnosis. Maintain separate assay and outcome custodians.
2. Obtain an aggregate recruitment description and an outcome-free donor/visit key with certified cross-cohort deduplication. Use one prespecified baseline visit per independent adult. Match the original whole-blood AD-versus-control endpoint. Before release, register diagnostic ascertainment, site eligibility and exclusions (MCI, uncertain or mixed diagnoses, wrong tissue, technical duplicates, nonbaseline visits).
3. Lock the exact probe crosswalk, order, version, original pipeline hash, software environment, class order and 0.5 threshold. All five selected assays must exist. Document measurement units, transformation, preprocessing cohort, probe-level QC and detection. Use shared biological specimens or traceable technical controls to demonstrate comparability over the forest's split range. Set acceptance tolerances from assay precision and replicate measurements before examining target outcomes. Gene-symbol replacement, target-fitted scaling, diagnostic-group filtering or structurally missing selected probes stop the study.
4. Prespecify a QC/missingness policy on assay grounds. Record isolated missing readings, their causes and frequency. Discovery medians may handle isolated missing readings only under a justified locked policy. Exclude failed specimens and retain an audit of exclusions. Validate any reduced-input implementation on discovery data, including precision, order, sporadic missingness and rejected missing columns. Confirm bridge equivalence without target labels.
5. Plan sample size by precision, using effective independent donor counts after exclusions. As a design example, about 93 independent subjects per class gives an approximate 95% half-width of 0.10 at sensitivity or specificity 0.63; use at least 100 per class as a planning floor and inflate for site clustering, attrition and uncertainty. A steward may return an aggregate adequacy decision. Finalize design using site counts and anticipated case mix before authorization.
6. Pre-register primary ROC-AUC, threshold-specific sensitivity and specificity; report PR-AUC, average precision, accuracy, balanced accuracy, F1, confusion counts, Brier and calibration. Report prevalence and complete denominators. Use donor/site-aware bootstrap intervals with whole clusters and document sparse sites; subgroup analyses by site, age and sex are descriptive when supported.
7. After independent review and **explicit user approval**, produce and hash a blinded prediction file exactly once. An independent evaluator joins locked outcomes by audited ID, reports all prespecified results including failures, and logs access. Any data-informed model or threshold change requires a new development version and independent evaluation set.

Until the gates clear, prioritize assay-bridge and donor-linkage work, followed by a separately registered multicohort RNA-seq development study. External diagnoses are unnecessary for the immediate follow-up.

## Reproduce only Stage 16A

```powershell
git switch audit/stage16-compatibility
.\.venv\Scripts\python.exe -m scripts.stage16_compatibility
.\.venv\Scripts\python.exe -m pytest -q tests/test_stage16_compatibility.py
```

## Stage 16A.1 decision record

**BLOCKED_NORMALIZATION.** Stop before scoring. This is a protocol draft; no signed lock or owner authorization is recorded.

| Requirement | Status | Evidence or outstanding decision |
|---|---|---|
| Probe identity | PASS | All five selected probes map uniquely by validated sequence. |
| Expression measurement compatibility | UNRESOLVED | No traceable numerical bridge at the five forest inputs. |
| Normalization compatibility | UNRESOLVED | Discovery deposit recipe and target reference cannot be reconciled from approved records. |
| Assay quality | UNRESOLVED | Detection, bead quality, missingness policy and acceptance thresholds require evidence. |
| Five-probe inference equivalence | PASS | Exact values and probabilities in seven discovery-only test scenarios. |
| Donor independence | UNRESOLVED | Signed donor and visit linkage outstanding. |
| Blinding incident review | UNRESOLVED | Independent adjudication outstanding. |
| Locked validation protocol | UNRESOLVED | Finalize assay tolerances, inclusion rules and analysis plan, then sign and hash. |
| Explicit owner authorization | NOT_AUTHORIZED | Separate Stage 16B decision required. |

Reproduce the Stage 16A.1 computational checks from the repository root:

~~~powershell
$env:LNCSIGNAL_INPUT_ROOT = (Get-Location).Path
$env:STAGE13_VERIFY_ROOT = (Get-Location).Path
.\.venv\Scripts\python.exe -m scripts.stage16_equivalence
.\.venv\Scripts\python.exe -m scripts.stage16_guarded_tests
.\.venv\Scripts\python.exe -m pytest tests/test_stage16_compatibility.py -q
~~~

### Test accounting

The Stage 15 report records 453 passes. The Stage 16A run added two tests, collecting 455 (445 passed, 10 guarded skips). Its reproducibility test was added afterward. Stage 16A.1 added the extended equivalence test, giving 457 collected (446 passed, 11 guarded skips). The two warnings came from the small-class fold-count fixture, which reduces outer folds from five to two and inner folds from three to two. Both integration root variables were set. The current runner also stops three native Parquet test paths before they open files. The historical report retained totals only, so the precise earlier ten-test membership cannot be certified from that report.

Current skipped tests from the guarded run:

- `tests.test_data_io.TestLoadSeriesMatrixHeader::test_real_gse140829_has_geo_accession` - Stage 16A input policy: GSE140829_series_matrix.txt.gz.
- `tests.test_stage08_integrity.TestGSE140829DiagnosisLocked::test_actual_technical_metadata_no_diagnosis` - Stage 16A input policy: technical_metadata.csv.
- `tests.test_stage08_integrity.TestGSE140829DiagnosisLocked::test_actual_parsing_report_says_locked` - Stage 16A input policy: parsing_report.json.
- `tests.test_stage08_integrity.TestMicroarrayExpressionFloat::test_actual_microarray_float[GSE140829]` - Sealed target expression (native Parquet reader).
- `tests.test_stage08_integrity.TestNoDuplicateSampleIds::test_actual_no_duplicate_in_locked_metadata` - Stage 16A input policy: technical_metadata.csv.
- `tests.test_stage08_integrity.TestMatrixOrientation::test_actual_parquet_features_on_rows[GSE140829-expression.parquet]` - Sealed target expression (native Parquet reader).
- `tests.test_stage08_integrity.TestParsingReportStructure::test_parsing_report_has_required_keys[GSE140829]` - Stage 16A input policy: parsing_report.json.
- `tests.test_stage08_integrity.TestParsingReportStructure::test_locked_report_has_diagnosis_locked_true` - Stage 16A input policy: parsing_report.json.
- `tests.test_stage10_integrity::test_real_blood_projection[GSE140829]` - Sealed target expression (native Parquet reader).
- `tests.test_stage10_integrity::test_raw_digests_against_original_inventory` - Stage 16A input policy: GSE140829_series_matrix.txt.gz.
- `tests.test_stage10_integrity::test_external_lock_and_crosswalk` - Stage 16A input policy: parsing_report.json.

The final Stage 16-specific suite passed all four tests. The 90 file hashes from d241304 matched before and after the audit, including the frozen V1 model SHA-256 `366e111cc59b9c1f0df2a62a6da066a99ff94b1244d8fb0412784d4d4e56baa0`.
