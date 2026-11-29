# Proposed v1.0.0-rc.1 (Sanitized Incremental Candidate)

Sanitized Stage 16–18 incremental integration candidate on branch `release/stage18-sanitized`, branched directly from `origin/main` (`852af26`). Adds manuscript handover, KEGG-free aggregate research explorer, bilingual presentation notes, repaired links, explicit allowlist (`release/sanitized_allowlist.csv`), and verification scripts.

## Scope and historical-exposure notice

- This branch excludes newly introduced individual-level SHAP waterfall figures, sample-ID-linked explainability reports, individual-dot plots, uncleared probe-sequence tables, internal privacy/governance audit records, and all 2,566 KEGG pathway rows in `dashboard/data/terms.csv` (plus KEGG bars in `manuscript/figures/05_pathway_enrichment.png` and `release/research_presentation.pptx`).
- **Important:** `release/stage18-sanitized` is an **incremental update**, not a historical remediation. It descends from `origin/main` (`852af26`), which still retains previously merged Stage 15 `outputs/tables/stage15/oof_*.csv` files and Stage 13 KEGG files. Those pre-existing remote artifacts require separate owner and institutional steward review.
- **Inherited documentation links:** All 32 new and modified Markdown files have zero broken relative links. Four broken links remain in inherited `origin/main` reports (`docs/stage10_annotation_report.md -> ../outputs/tables/stage10/pytest.log`, `docs/stage11_differential_expression_report.md -> ../outputs/tables/stage11/pytest.log`, `docs/stage12_coexpression_report.md -> ../outputs/tables/stage12/sample_audit.csv`, and `docs/stage12_coexpression_report.md -> ../outputs/tables/stage12/pytest.log`) because those local log/audit artifacts were untracked/gitignored on `origin/main`.
- Do not push, merge, or tag until the owner reviews `release/sanitized_allowlist.csv`, third-party notices in [CONTRIBUTING.md](CONTRIBUTING.md), and unresolved permissions.

~~~powershell
git push -u origin release/stage18-sanitized
gh pr create --base main --head release/stage18-sanitized --title "Integrate publication-reviewed Stage 16-18 research package" --body-file docs/RELEASE_NOTES.md
~~~
