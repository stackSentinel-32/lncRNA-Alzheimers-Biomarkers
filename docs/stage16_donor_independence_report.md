# Stage 16A.1 donor independence

**UNRESOLVED.** The discovery GEO study description identifies cross-European AddNeuroMed recruitment. The local dataset registry describes GSE140829 as UCLA/UCSF. These summaries identify study provenance, but do not establish who contributed material, whether specimens were transferred, or whether particular people enrolled in both studies.

| Linkage item | Available evidence | Outstanding evidence |
|---|---|---|
| Unique donors | Discovery has 273 binary analysis profiles with unique sample-description codes. The target has 587 profiles in the Stage 08 audit. | Stable pseudonymous person key covering both sources or custodian-performed linkage. |
| Visits and repeats | Discovery chip barcode groups capture technical grouping. Target technical batches are documented in aggregate. | Visit order/date offsets, specimen and aliquot IDs, technical replicate and repeat-draw flags. |
| Cohorts and institutions | AddNeuroMed versus UCLA/UCSF attribution. Eight discovery center codes were reported across the source series. | Site-level recruitment, partner biobanks, specimen transfers, site-code dictionary and recruitment windows for both series. |
| Documented overlap | Stage 16A recorded shared donors between GSE63061 and GSE63060, a different comparison. | No certified intersection or confirmed zero intersection for GSE63061 versus GSE140829. Recruitment dates and completeness of linkage remain unverified. |

**Custodian request.** Privately link source registries to the actual 273 discovery profiles and eligible target specimens. Return a signed, versioned outcome-free report with input hashes, linkage method, coverage, counts of matched, unmatched and indeterminate donors, and ambiguity/duplicate handling. Provide opaque assay, donor, visit and technical-replicate keys plus site and recruitment windows. Keep identifiers and the re-identification key with the custodian. If sharing common pseudonyms is prohibited, return an audited eligible donor list and aggregate linkage disposition. Apply a prospectively locked one-baseline-visit rule only after the steward has adjudicated repeat records. Distinct GSMs, centers or chip IDs cannot settle donor identity.

Evidence: config/datasets.yaml, discovery series summary, docs/ml_modeling_report.md, Stage 08 data audit and outputs/tables/stage16/donor_overlap_audit.csv. No target participant records inspected.
