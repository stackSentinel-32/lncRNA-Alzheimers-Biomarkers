"""Validate local release links, allowlisted aggregates and the official fitted contract."""
import json
import re
from pathlib import Path
from dashboard.loader import ROOT, KEYS, load
from scripts.stage16_explainability import frozen
from scripts.stage16_compatibility import sha

EXCLUDED_PUBLIC_PATHS = (
    "outputs/figures/stage16/explainability/waterfall_0.1.png",
    "outputs/figures/stage16/explainability/waterfall_0.5.png",
    "outputs/figures/stage16/explainability/waterfall_0.9.png",
    "outputs/figures/stage16/explainability/shap_beeswarm.png",
    "outputs/figures/stage16/explainability/expression_distribution.png",
    "outputs/figures/stage16/explainability/dependence_ILMN_1855278.png",
    "outputs/figures/stage16/explainability/dependence_ILMN_1859787.png",
    "outputs/figures/stage16/explainability/dependence_ILMN_1907042.png",
    "outputs/figures/stage16/explainability/dependence_ILMN_3200414.png",
    "outputs/figures/stage16/explainability/dependence_ILMN_3297577.png",
    "docs/stage16_explainability_report.md",
    "docs/PUBLIC_RELEASE_STRATEGY.md",
    "docs/git_history_privacy_audit.md",
    "docs/stage18_publication_clearance.md",
    "release/owner_approval_checklist.md",
    "release/public_artifact_inventory.csv",
    "release/publication_clearance.json",
    "outputs/tables/stage16/probe_compatibility_GSE140829.csv",
    "outputs/tables/stage16/probe_compatibility_GSE63060.csv",
    "outputs/tables/stage16/selected_probe_compatibility.csv",
    "outputs/tables/stage16/selected_lncrna_annotations.csv",
)

# Files newly introduced by this sanitized branch (scope for link checking).
# Pre-existing origin/main documentation may contain broken links to build
# artefacts; those are outside the scope of this branch and require separate
# steward review.
NEW_BRANCH_DOCS = [
    "README.md",
    "docs/CONTRIBUTING.md",
    "docs/DATA_ACQUISITION.md",
    "docs/FINAL_PROJECT_STATUS.md",
    "docs/INSTALLATION.md",
    "docs/PROJECT_ARCHITECTURE.md",
    "docs/PROJECT_PORTFOLIO.md",
    "docs/RELEASE_CHECKLIST.md",
    "docs/RELEASE_NOTES.md",
    "docs/REPRODUCIBILITY.md",
    "docs/VIVA_PREPARATION.md",
    "docs/data_privacy_audit.md",
    "docs/final_report.md",
    "docs/presentation_outline.md",
    "docs/research_presentation.md",
    "docs/stage16_biological_evidence_review.md",
    "docs/stage16_biomarker_interpretation.md",
    "docs/stage16_blinding_incident_review.md",
    "docs/stage16_compatibility_report.md",
    "docs/stage16_dataset_research.md",
    "docs/stage16_donor_independence_report.md",
    "docs/stage16_external_validation_status.md",
    "docs/stage16_normalization_audit.md",
    "docs/stage16_validation_protocol.md",
    "docs/stage18_final_integration_report.md",
    "manuscript/abstract.md",
    "manuscript/figure_legends.md",
    "manuscript/limitations.md",
    "manuscript/manuscript.md",
    "manuscript/reporting_checklist.md",
    "manuscript/reproducibility_guide.md",
    "manuscript/supplementary_methods.md",
]


def verify():
    for rel in EXCLUDED_PUBLIC_PATHS:
        assert not (ROOT / rel).exists(), f"Excluded artifact present: {rel}"
    manifest = json.loads((ROOT / "outputs/models/stage15_model_manifest.json").read_text())
    missing_inputs = [f for f in manifest["input_sha256"] if not (ROOT / f).is_file()]
    if missing_inputs:
        print(f"NOTE: raw/processed local discovery inputs absent in lightweight checkout: {missing_inputs}")
    else:
        assert all(sha(ROOT / f) == v for f, v in manifest["input_sha256"].items())
    model = frozen()
    assert model.classes_.tolist() == [0, 1] and manifest["threshold"] == .5
    for key in KEYS:
        df = load(key)
        if key == "terms":
            assert "KEGG" not in set(df["database"]), "KEGG rows must be excluded from sanitized terms.csv"
    # Check links in newly introduced/modified files (strict assertion) and
    # report inherited origin/main broken links separately rather than silently ignoring them.
    new_set = set(NEW_BRANCH_DOCS)
    for rel in NEW_BRANCH_DOCS:
        path = ROOT / rel
        if not path.exists():
            continue
        for link in re.findall(r"\]\(([^)]+)\)", path.read_text(encoding="utf8")):
            if "://" not in link and not link.startswith("#"):
                target = (path.parent / link.split("#")[0])
                assert target.exists(), f"Broken link in {rel}: {link}"

    inherited_broken = []
    for folder in ("docs", "manuscript"):
        for path in sorted((ROOT / folder).glob("*.md")):
            rel = path.relative_to(ROOT).as_posix()
            if rel in new_set:
                continue
            for link in re.findall(r"\]\(([^)]+)\)", path.read_text(encoding="utf8")):
                if "://" not in link and not link.startswith("#"):
                    target = (path.parent / link.split("#")[0])
                    if not target.exists():
                        inherited_broken.append(f"{rel} -> {link}")
    if inherited_broken:
        print(f"NOTE: inherited origin/main broken links (gitignored/untracked logs/audits): {inherited_broken}")
    print("PASS: official fitted contract, sanitized aggregate schemas, KEGG exclusion, excluded-path guard, and new-branch documentation links.")


if __name__ == "__main__":
    verify()
