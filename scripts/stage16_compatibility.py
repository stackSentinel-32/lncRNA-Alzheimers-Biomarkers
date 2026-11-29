"""Outcome-free audit. Only curated probe mappings are permitted holdout inputs."""
import hashlib
import json
import platform
import subprocess
from importlib.metadata import version
from pathlib import Path

import joblib
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/"outputs/tables/stage16"
EXPECTED="366e111cc59b9c1f0df2a62a6da066a99ff94b1244d8fb0412784d4d4e56baa0"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def save(name,data):
    (OUT/name).write_text(json.dumps(data,indent=2)+"\n")


def mapping(series):
    if series not in ("GSE63060","GSE63061","GSE140829"):
        raise ValueError("Unapproved annotation input")
    return pd.read_csv(ROOT/f"data/annotations/{series}_probe_mapping.csv",dtype=str).fillna("")


def classify(r,target):
    if len(r.sequence)!=50 or not set(r.sequence)<=set("ACGT") or not r.validated_gene:
        raise ValueError("Incomplete frozen source annotation")
    seq=target[target.sequence.eq(r.sequence)]
    valid=target.mapping_status.eq("VALIDATED_UNIQUE_LNCRNA")
    exact=seq[seq.validated_gene.eq(r.validated_gene)&seq.mapping_status.eq("VALIDATED_UNIQUE_LNCRNA")]
    gene=target[valid & target.validated_gene.eq(r.validated_gene)]
    if len(exact)==1 and len(seq)==1:
        status="EXACT_SEQUENCE_MATCH"
    elif len(seq):
        status="AMBIGUOUS_MAPPING"
    elif len(gene):
        status="SAME_GENE_DIFFERENT_PROBE"
    elif target.candidate_lncrna_genes.str.split("|",regex=False).map(lambda g:r.validated_gene in g).any():
        status="AMBIGUOUS_MAPPING"
    else:
        status="NOT_AVAILABLE"
    return dict(probe=r.probe_id,gene=r.validated_gene,sequence=r.sequence,classification=status,
                identical_id=bool(target.probe_id.eq(r.probe_id).any()),
                exact_sequence_ids=";".join(seq.probe_id),validated_gene_ids=";".join(gene.probe_id))


def run():
    OUT.mkdir(parents=True,exist_ok=True)
    paths=subprocess.check_output(["git","diff","--name-only","6762762","e29d89d"],cwd=ROOT,text=True).splitlines()
    paths=sorted(set(paths)|{str(p.relative_to(ROOT).as_posix()) for d in ["outputs/models","outputs/figures/stage15","outputs/tables/stage15"] for p in (ROOT/d).glob("*") if p.is_file()}|{"docs/ml_modeling_report.md","docs/model_freeze_manifest.md"})
    before={f:sha(ROOT/f) for f in paths if (ROOT/f).is_file()}
    file=ROOT/"outputs/models/stage15_development_model.joblib"
    m=json.loads((file.parent/"stage15_model_manifest.json").read_text())
    assert sha(file)==EXPECTED==m["model_sha256"]
    model=joblib.load(file)
    ids=model.feature_names_in_.tolist()
    active=model[:-1].get_feature_names_out().tolist()
    assert ids==m["input_probe_ids"] and active==m["active_probe_ids"] and model.classes_.tolist()==[0,1]
    hashes={p:sha(ROOT/p) for p in m["input_sha256"]}
    assert hashes==m["input_sha256"]
    subprocess.run(["git","merge-base","--is-ancestor",m["git_commit"],"HEAD"],check=True)
    im=model.named_steps["impute_encode"].named_transformers_["numeric"].named_steps["imputer"]
    forest=model.named_steps["model"]
    for k,v in forest.get_params().items():
        assert m["parameters"]["model__"+k]==v
    save("frozen_model_audit.json",dict(hash=EXPECTED,manifest=m,verified_input_hashes=hashes,
         ordered_inputs=ids,selected=active,imputation=im.statistics_.tolist(),variance_mask=model["low_variance"].get_support().tolist(),
         means=model["scale"].mean_.tolist(),scales=model["scale"].scale_.tolist(),selection=model["select"].get_support().tolist(),
         forest=forest.get_params(),classes=model.classes_.tolist(),python=platform.python_version(),
         installed={k:version(k) for k in m["package_versions"]}))
    for record in json.loads((ROOT/"outputs/tables/stage10/annotation_sources.json").read_text()):
        if Path(record["file"]).name.startswith("GPL"):
            assert sha(ROOT/record["file"])==record["sha256"]
    src=mapping("GSE63061").set_index("probe_id",drop=False).loc[ids]
    selected=[]
    for series in ["GSE63060","GSE140829"]:
        target=mapping(series)
        # Index ambiguous candidates once to avoid repeatedly splitting the full mapping.
        rows=[classify(r,target.loc[target.sequence.eq(r.sequence)|target.validated_gene.eq(r.validated_gene)|
                    target.probe_id.eq(r.probe_id)|target.candidate_lncrna_genes.str.contains(r.validated_gene,regex=False)]) for r in src.itertuples()]
        df=pd.DataFrame(rows).assign(series=series)
        df.to_csv(OUT/f"probe_compatibility_{series}.csv",index=False)
        selected.append(df[df.probe.isin(active)])
        print(series,df.classification.value_counts().to_dict(),selected[-1][["probe","classification"]].to_dict("records"))
    pd.concat(selected).to_csv(OUT/"selected_probe_compatibility.csv",index=False)
    after={f:sha(ROOT/f) for f in before}
    assert before==after
    save("artifact_hashes_verification.json",dict(before=before,after=after,identical=True))


if __name__=="__main__":
    run()
