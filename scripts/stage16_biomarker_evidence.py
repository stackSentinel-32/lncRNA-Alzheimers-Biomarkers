"""Join the frozen IDs to existing Stage 10-13 evidence without retesting enrichment."""
import gzip
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scripts.stage16_explainability import GENES, ROOT, OUT, FIG, savefig

TABLES = OUT.parent


def transcript_history(annotation):
    """Find exact forward matches to full v50 transcripts; compare stable transcript IDs locally."""
    wanted = annotation.set_index("stable_id").sequence.to_dict()
    all_ids = {g: [] for g in wanted}
    exact = {g: [] for g in wanted}
    previous_gene = previous_id = None
    parts = []
    with gzip.open(ROOT/"data/optional_raw_data/gencode.v50.transcripts.fa.gz","rt") as stream:
        from itertools import chain
        for line in chain(stream, [">EOF|EOF"]):
            if not line.startswith(">"):
                if previous_gene in wanted:
                    parts.append(line.strip())
                continue
            if previous_gene in wanted:
                all_ids[previous_gene].append(previous_id)
                if wanted[previous_gene] in "".join(parts):
                    exact[previous_gene].append(previous_id)
            previous_id, gene_version = line[1:].strip().split("|")[:2]
            previous_gene = gene_version.split(".")[0]
            parts = []
    archive = pd.read_csv(OUT/"regional_gencode_v44_snapshot.csv").fillna("").set_index("stable_id")
    annotation["v50_gene_transcripts"] = annotation.stable_id.map(lambda g:"|".join(all_ids[g]))
    annotation["exact_probe_transcripts"] = annotation.stable_id.map(lambda g:"|".join(exact[g]))
    annotation["v44_shared_transcript_ids"] = annotation.stable_id.map(lambda g:len(
        {i.split(".")[0] for i in all_ids[g]} &
        {i.split(".")[0] for i in archive.loc[g,"same_strand_v44_transcripts"].split("|")}))
    assert all(exact.values())


def run():
    probes = list(GENES)
    source = pd.read_csv(ROOT/"data/annotations/GSE63061_probe_mapping.csv").set_index("probe_id").loc[probes]
    ref = pd.read_parquet(ROOT/"data/annotations/lncrna_reference.parquet").set_index("stable_id")
    hits = pd.read_csv(TABLES/"stage10/sequence_hits.tsv",sep="\t",header=None,
                       names=["sequence","gene","distance","transcript","orientation","biotype"])
    rows = []
    aliases = ["PINT|LincRNA-Pint|MKLN1-AS1","AC003102.1","C1orf132","",""]
    for (probe,gene),alias in zip(GENES.items(),aliases,strict=True):
        item = source.loc[probe]
        assert item.validated_gene==gene and item.mapping_status=="VALIDATED_UNIQUE_LNCRNA"
        hit = hits.loc[(hits.sequence==item.sequence)&(hits.distance==0)&(hits.orientation=="+")]
        assert set(hit.gene)=={ref.loc[gene,"gene_id"]}
        rows.append(dict(probe=probe,**ref.loc[gene].to_dict(),stable_id=gene,
                         alias=alias,historical_platform_label=item.symbol,platform_accessions=item.accessions,
                         sequence=item.sequence,stage10_exact_support_transcript="|".join(hit.transcript),
                         specificity=item.mapping_status,annotation_link=f"https://www.ensembl.org/Homo_sapiens/Gene/Summary?g={gene}"))
    annotation=pd.DataFrame(rows)
    transcript_history(annotation)
    annotation.to_csv(OUT/"selected_lncrna_annotations.csv",index=False)
    cross=pd.read_csv(TABLES/"stage11/brain_blood_comparison.csv").query("dataset_blood=='GSE63061'")
    rep=pd.read_csv(TABLES/"stage11/blood_replication_summary.csv")
    cross=cross.set_index("feature_id_blood").loc[probes].join(rep.set_index("feature_id_d")[
        ["effect_r","fdr_r","directional_fdr","replication","opposed_probes_d"]])
    cross.index.name="probe"
    cross["brain_mapping"]=["accepted Entrez 378805","unresolved NCBI Ensembl conflict",
                            "unresolved NCBI biotype/link","no accepted crosswalk","no accepted crosswalk"]
    fg=pd.read_csv(TABLES/"stage12/enrichment_foreground.csv.gz")
    partners=pd.read_csv(TABLES/"stage12/edge_summary.csv")
    edge=partners[partners.lnc_entrez.eq(378805)]
    strong=fg[fg.lnc_entrez.eq(378805)].merge(edge,on=["lnc_entrez","coding_entrez","direction"],validate="one_to_one")
    assert len(strong)==2 and strong.direction.eq("positive").all()
    cross["strong_brain_partners"]=["|".join(strong.coding_symbol),None,None,None,None]
    cross["GO_Reactome_KEGG"]=["ineligible: only 2 strong positive and 0 strong negative partners"]+["no accepted brain lncRNA measurement"]*4
    cross.to_csv(OUT/"cross_tissue_evidence.csv")
    result=annotation.set_index("probe")[["stable_id","symbol"]].join(cross[["effect_blood","fdr_blood","effect_r","fdr_r","effect_brain","fdr_brain","replication","brain_mapping","GO_Reactome_KEGG"]])
    for name,columns in [("frozen_model_feature_importance",["importance","rank","tree_sd"]),
                         ("shap_feature_importance",["mean_abs_shap"]),("prediction_relationships",["shap_expression_rho","pdp_high_minus_low","max_abs_other_rho"])]:
        result=result.join(pd.read_csv(OUT/f"{name}.csv").set_index("probe")[columns])
    perm=pd.read_csv(OUT/"heldout_permutation_importance.csv")
    for scheme in perm.scheme.unique():
        summary=perm[perm.scheme.eq(scheme)].groupby("probe").mean_drop.agg(["mean","std","min"])
        result=result.join(summary.add_prefix(scheme+"_auc_drop_"))
    stable=pd.read_csv(OUT/"probe_selection_stability.csv").query("selector=='anova_f' and k==5")
    result["selected_of_10"]=stable.query("mode=='chip' and seed in [42,137]").groupby("probe").selection_count.sum()
    result["selected_of_4_centers"]=stable.query("mode=='center' and seed==42").set_index("probe").selection_count
    tech=pd.read_csv(OUT/"technical_confounding_analysis.csv")
    for response in ["SHAP","expression"]:
        sig=tech[(tech.q<.05)&tech.response.eq(response)].groupby("probe").variable.agg("|".join)
        result[response+"_technical_q_lt_05"]=sig.reindex(result.index).fillna("none")
    result["external_sequence_exact"]=True
    result["external_status"]="BLOCKED_NORMALIZATION"
    result["literature_support"]=["AD vascular amyloid locus and brain RNA association; oxidative stress experiments in other models",
                                   "no verified direct AD evidence","miRNA and host-locus evidence indirect for host transcript",
                                   "no verified relevant evidence","no verified relevant evidence"]
    result.to_csv(OUT/"biomarker_evidence_summary.csv")
    view=pd.DataFrame({"Discovery DE q < .05":result.fdr_blood.lt(.05),"Exact replication assay":result.fdr_r.notna(),
                       "Stage 11 replicated":result.replication.fillna("").eq("Replicated"),
                       "Eligible brain DE":result.fdr_brain.notna(),"External sequence match":result.external_sequence_exact})
    sns.heatmap(view.astype(int),annot=view.replace({True:"yes",False:"no"}).values,fmt="",cmap="Blues",
                cbar=False,linewidths=1,linecolor="white")
    plt.xticks(rotation=30,ha="right")
    plt.title("Evidence available for the five discovery probes")
    savefig("biological_evidence")


if __name__=="__main__":
    run()
