# Stage 18 final integration audit

**CONDITIONAL.** The local research package is suitable for academic review and collaborator testing. Public release needs owner review of historical sample-level discovery artifacts, redistribution terms and contributor metadata. Clinical validation remains open.

## Scope and scientific evidence

The original guide calls for a report, ten-slide talk, English/Hinglish captions, evidence table and link checks. See [final report](final_report.md), [talk](presentation_outline.md), [claim inventory](../manuscript/evidence_traceability.csv) and [verification](REPRODUCIBILITY.md). The extended presentation, manuscript PDF and Word copy are under release/. The machine-readable release manifest lists the individual deliverables and digests.

Four series contributed 388, 329, 587 and 289 expression profiles (1,593 total). Only 273 GSE63061 profiles entered discovery ML. The annotation inventory records 605 probes covering 572 discovery genes, and 4,811 annotated brain lncRNAs. Across all three blood arrays, 351 genes have shared linked IDs and 342 have an identical-sequence measurement. Both definitions are preserved. Three discovery blood probes met FDR .05; none replicated. Brain DE identified 1,067 genes. The brain partner analysis used 16,799 measured coding genes as background. No frozen candidate qualified for pathway testing.

In nested internal model-family selection, ROC-AUC was .7017 (chip bootstrap .6391–.7601), PR-AUC .6967, accuracy 63.37%, sensitivity .6259, specificity .6418, balanced accuracy .6338 and Brier .2165. TN/FP/FN/TP were 86/48/52/87. Repeated optimization did not justify replacing V1. MIR29B2CHG contributed most in discovery, with center-associated expression. GSE63060 supports three of the five frozen assays; GSE140829 supports all five by sequence. Scale compatibility, assay QC, donor/visit independence, independent review of the search snippet and owner authorization remain unresolved. No target predictions were generated.

## Software and exports

Launch the ten-page explorer from the repository root with the PowerShell command in [installation](INSTALLATION.md). Its fixed aggregate loader checks SHA-256 and column order. The optional button scores a predefined median vector with the checksum-verified model. No patient input control exists. Curves use grouped held-out discovery predictions represented as aggregate coordinates. The network uses a curated display subgraph; pathway controls filter existing significant tests. Analysis code stays outside startup.

Word exported the report to a five-page PDF and DOCX. The manuscript text is complete; graphs and legends remain in the separate Stage 17 figure package. Checked all five page previews and extracted text on each PDF page. The PowerPoint export contains 20 slides with 20 notes parts. The ten-slide academic version is separately available as Markdown. Neither author approval nor journal formatting is finalized.

## Checks actually run

- On Windows Python 3.12, both integration roots pointed to the project. Guarded full suite: **452 passed, 0 failed, 11 skipped, two warnings, 75.63 seconds**. The 460-test historical all-pass configuration differs from this 463-test collection (three new dashboard checks). This run prevented two reads of the holdout series matrix, two technical metadata reads, four parsing-report reads and three native Parquet accesses. Test identifiers appear in the [prior protocol](stage16_validation_protocol.md). Warnings came from synthetic outer/inner fold reduction.
- Final dashboard tests in an isolated Git-index archive: **3 passed in 5.32 seconds**. Used the installed environment with no ignored raw directories in the checkout. Fresh dependency installation and complete research regeneration were not tested. A real headless Chrome session rendered the overview over loopback. The remaining views were exercised through Streamlit AppTest.
- Manuscript verifier, file/scheme checks, frozen order and class verification, compileall and pip check passed. The original 90 artifact digests and three discovery-input hashes matched. V1 SHA-256 is 366e111cc59b9c1f0df2a62a6da066a99ff94b1244d8fb0412784d4d4e56baa0.
- Local link scan covered README, docs and manuscript Markdown targets in this populated checkout. No missing local targets were found in that scan. HTTP availability, heading anchors and availability of ignored files to fresh clones are distinct checks.
- The sanitized branch `release/stage18-sanitized` is rooted directly at `origin/main` (`852af26`), preserving all original collaborator commits and the frozen V1 artifact while excluding the six unsanitized Stage 16–18 commits (`d241304`–`13d2194`) and local experimental branches (`a87a1fc`, `743a998`, `0e6a8af`). No history was rewritten.

## Release decision

Read [privacy audit](data_privacy_audit.md), [citation and attribution review](CONTRIBUTING.md), [pre-submission checklist](../manuscript/reporting_checklist.md) and [sanitized release notes](RELEASE_NOTES.md). Proposed version v1.0.0-rc.1 is untagged. No internet publication, holdout evaluation or Stage 16A.2 experiment was performed. Note that pre-existing Stage 15 `oof_*.csv` and Stage 13 KEGG files on `origin/main` (`852af26`) require separate owner/steward review.
