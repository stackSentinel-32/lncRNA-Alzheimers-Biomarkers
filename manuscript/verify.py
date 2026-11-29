"""Verify aggregate manuscript evidence from the repository root."""
import hashlib
import json
from pathlib import Path

import pandas as pd
from sklearn.metrics import auc, confusion_matrix, precision_recall_curve, roc_auc_score

root = Path(__file__).resolve().parents[1]
tables = root / 'outputs/tables'

# Text file extensions whose canonical SHA-256 is computed after CRLF→LF normalisation.
# Binary files (.joblib, .png, .pdf, .pptx, .docx, .parquet, .gz) are never normalised.
_TEXT_EXTS = frozenset(['.md', '.csv', '.json', '.py', '.bib', '.txt', '.yml', '.yaml', '.rst'])


def _is_text(path):
    return path.suffix.lower() in _TEXT_EXTS or path.name == '.gitignore'


def digest(path):
    """Return the canonical SHA-256 for a file.

    For text types (see _is_text) line endings are normalised CRLF→LF before
    hashing so that the result is identical across Windows (core.autocrlf=true)
    and Linux/macOS (core.autocrlf=false) checkouts.  Binary artifacts are
    hashed from their raw bytes without any normalisation.
    """
    raw = path.read_bytes()
    if _is_text(path):
        raw = raw.replace(b'\r\n', b'\n')
    return hashlib.sha256(raw).hexdigest()


def baseline_digest(path):
    """Return the Stage 1-15 baseline SHA-256 for artifact_hashes_verification.json['before'].

    Those 90 historical hashes were recorded on a Windows CRLF checkout prior to
    the canonical LF release policy: 18 binary files (.png, .gz, .joblib) must
    match exact raw bytes without normalisation, while 72 text files must match
    the recorded CRLF representation regardless of checkout line-ending settings.
    """
    raw = path.read_bytes()
    if not _is_text(path):
        return hashlib.sha256(raw).hexdigest()
    return hashlib.sha256(raw.replace(b'\r\n', b'\n').replace(b'\n', b'\r\n')).hexdigest()

EXCLUDED_FROM_PUBLIC = {
    'outputs/tables/stage16/selected_probe_compatibility.csv',
}

skipped_excluded = []
for row in pd.read_csv(root/'manuscript/evidence_traceability.csv').itertuples():
    if len(row.sha256) == 64:
        target = root / row.source
        if row.source in EXCLUDED_FROM_PUBLIC and not target.exists():
            skipped_excluded.append(row.source)
            continue
        assert digest(target) == row.sha256, row.source
baseline = json.loads((tables/'stage16/artifact_hashes_verification.json').read_text())['before']
# The Stage 1-15 baseline hashes are verified without mutating the historical
# JSON manifest: raw bytes for binaries, CRLF-normalised text for the 72 text files.
baseline_fails = [(name, value) for name, value in baseline.items()
                  if baseline_digest(root/name) != value]
assert not baseline_fails, (
    f'Stage 1-15 scientific baseline mismatch: {[n for n,_ in baseline_fails]}'
)
# V1 frozen model — always raw bytes, never text-normalised
assert hashlib.sha256((root/'outputs/models/stage15_development_model.joblib').read_bytes()).hexdigest() == '366e111cc59b9c1f0df2a62a6da066a99ff94b1244d8fb0412784d4d4e56baa0'
for cohort,total,significant in [('GSE63061',605,3),('GSE63060',1125,6),('GSE125583',2157,1067)]:
    q = pd.read_csv(tables/f'stage11/{cohort}_differential_expression.csv').fdr
    assert (q.notna().sum(),q.lt(.05).sum()) == (total,significant)
oof = pd.read_csv(tables/'stage15/oof_selection_procedure.csv')
y,p = oof.true_label,oof.oof_probability_ad
assert oof.sample_id.is_unique and len(y)==273
assert round(roc_auc_score(y,p),4)==.7017
precision,recall,_ = precision_recall_curve(y,p)
assert round(auc(recall,precision),4)==.6967
assert confusion_matrix(y,p>=.5).ravel().tolist()==[86,48,52,87]
for folder,name in [('stage15','nested_cv_summary'),('stage16','biomarker_evidence_summary')]:
    assert digest(root/f'manuscript/tables/{name}.csv')==digest(tables/f'{folder}/{name}.csv')
if skipped_excluded:
    print(f'NOTE: skipped intentionally excluded local artifacts: {skipped_excluded}')
print('PASS: manuscript evidence digests, DE counts, prediction metrics, aggregate tables and frozen baseline.')
