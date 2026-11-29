"""Local aggregate research explorer. Launch with python -m streamlit run app.py."""
import streamlit as st
from dashboard.loader import ROOT, load

st.set_page_config(page_title="lncSignal-AD | Research explorer",layout="wide")
pages = ["Overview","Cohorts","Differential expression","Brain network","Pathways","Internal prediction",
         "Feature explanations","Illustrative model","External compatibility","Documentation"]
page = st.sidebar.radio("Research explorer",pages)
st.sidebar.caption("Research use only · External validation blocked")
st.title(page)
table = st.cache_data(load)

def figure(path, caption):
    file = ROOT / "outputs/figures" / path
    if file.is_file():
        st.image(str(file),caption=caption)
    else:
        st.info("Optional figure unavailable in this checkout.")

def render():
    if page=="Overview":
        st.header("Blood lncRNA signals in Alzheimer’s disease")
        st.write("Three discovery probes differed at FDR below 5%. None met the blood replication criterion. A separate fusiform-gyrus analysis found 1,067 associated genes.")
        for col,(label,value) in zip(st.columns(4),[("Expression profiles","1,593"),("ML samples","273"),("Discovery probes","605"),("Frozen probes","5")]):
            col.metric(label,value)
        st.write("Internal accuracy: 63.37% at the fixed 0.5 threshold. Stage 16B: BLOCKED_NORMALIZATION.")
        st.write("Sequence audit → cohort-specific expression analysis → chip-separated model selection → assay-transfer audit.")
        st.metric("Internal ROC-AUC","0.7017",help="Nested model-family selection, with 63.37% accuracy at threshold 0.5.")
    elif page=="Cohorts":
        st.write("GSE63061 and GSE63060 are discovery and replication blood arrays. GSE125583 supplies brain RNA-seq. GSE140829 is a sealed blood cohort.")
        st.dataframe(table("cohorts"),hide_index=True)
    elif page=="Differential expression":
        data=table("de")
        cohort=st.selectbox("Cohort",data.dataset.unique())
        query=st.text_input("Gene symbol or feature ID")
        hits=data[(data.dataset==cohort)&(data.symbol.fillna("").str.contains(query,case=False,regex=False)|data.feature_id.astype(str).str.contains(query,case=False,regex=False))]
        st.dataframe(hits,hide_index=True)
        st.caption("BH q < .05. Two discovery hits lack comparable replication assays; MIR29B2CHG missed directional replication FDR.")
        figure("stage11/GSE63061_volcano.png","Discovery blood | processed-intensity effects")
    elif page=="Brain network":
        data=table("network")
        gene=st.selectbox("Displayed lncRNA",sorted(data.lnc_symbol.unique()))
        st.dataframe(data[data.lnc_symbol==gene],hide_index=True)
        figure("biology/coexpression_network.png","Adjusted statistical associations in fusiform gyrus")
    elif page=="Pathways":
        data=table("terms")
        db=st.selectbox("Library",data.database.unique())
        direction=st.selectbox("Correlation direction",["positive","negative"])
        query=st.text_input("Pathway name contains")
        data=data[(data.database==db)&(data.direction==direction)&data.term.str.contains(query,case=False,regex=False)]
        gene=st.selectbox("Partner-list Entrez ID",["All",*sorted(data.lnc_entrez.unique())])
        q=st.number_input("Maximum global BH q",0.,.05,.05,format="%.4f")
        if gene!="All": data=data[data.lnc_entrez==gene]
        st.dataframe(data[data.q<=q],hide_index=True)
        st.caption("Background: 16,799 measured coding genes. None of the five blood candidates had an eligible brain list.")
        st.caption("Attribution: Reactome data under CC0 1.0 (reactome.org/license); Gene Ontology BP under CC BY 4.0 (Gene Ontology Consortium, geneontology.org/page/use-and-license). KEGG terms omitted from public redistribution.")
    elif page=="Internal prediction":
        st.write("One outer-fold score per discovery sample. The nested selection procedure could choose different model families in different folds.")
        st.dataframe(table("metrics"),hide_index=True)
        curves=table("curves")
        kind=st.radio("Curve",["ROC","PR"],horizontal=True)
        st.line_chart(curves[curves.curve==kind],x="x",y="y",x_label="False-positive rate" if kind=="ROC" else "Recall",y_label="Sensitivity" if kind=="ROC" else "Precision")
        st.write("Confusion counts at 0.5: TN 86 ? FP 48 ? FN 52 ? TP 87. Chip-bootstrap ROC-AUC interval: 0.6391?0.7601.")
        st.dataframe(table("models"),hide_index=True)
        st.table({"Exploratory refit":["V1 fixed","RF without bootstrap","Gradient boosting","RF leaf size 10","Advanced selection"],"Mean chip AUC":[.7148,.7259,.7216,.7165,.6948],"Center AUC":[.5987,.5642,.5889,.6187,.5315]})
        st.caption("V2 and both post hoc searches were inconclusive. Fixed V1 refits averaged .7148 across three chip seeds and .5987 across pooled held-out centers.")
    elif page=="Feature explanations":
        data=table("panel")
        gene=st.selectbox("Probe",data.probe.tolist())
        st.dataframe(data[data.probe==gene].T.astype(str))
        figure("stage16/explainability/dependence_"+gene+".png","Discovery-only SHAP and partial dependence")
        for name in ["shap_beeswarm","heldout_permutation","feature_stability","probe_correlation"]:
            figure("stage16/explainability/"+name+".png",name.replace("_"," "))
        st.caption("Individual-level sample scatter, beeswarm, and waterfall plots are omitted from this public sanitized branch.")
    elif page=="Illustrative model":
        st.write("A predefined synthetic profile combines discovery medians. This demonstration supplies no performance evidence.")
        if st.button("Score synthetic median profile"):
            import numpy as np
            from scripts.stage16_equivalence import selected_input
            from scripts.stage16_compatibility import EXPECTED, sha
            import joblib
            f=ROOT/"outputs/models/stage15_development_model.joblib"
            if not f.exists(): st.info("Optional frozen artifact unavailable."); return
            if sha(f)!=EXPECTED: raise ValueError("Frozen model checksum mismatch")
            model=joblib.load(f)
            ranges=table("ranges").set_index("probe")
            if model.classes_.tolist()!=[0,1] or not np.isfinite(ranges).all().all() or not ranges["median"].between(ranges["min"],ranges["max"]).all():
                raise ValueError("Invalid demonstration inputs")
            score=selected_input(ranges[["median"]].T.astype("float32"),model)[0,1]
            st.metric("Illustrative research-model AD-class score",f"{score:.3f}")
    elif page=="External compatibility":
        st.header("BLOCKED_NORMALIZATION")
        st.table({"Cohort":["GSE63060","GSE140829"],"Exact / 605":[355,592],"Exact / 5":[3,5]})
        st.write("Seven discovery-only checks gave zero probability difference. Independent donor linkage, calibrated assay units, probe detection, blinding review and owner authorization remain outstanding.")
    else:
        st.markdown((ROOT/"manuscript/abstract.md").read_text(encoding="utf8"))
        st.write("Open manuscript/manuscript.md and manuscript/reproducibility_guide.md in your checkout. Contributor roles and citation metadata require owner confirmation.")
        st.link_button("Project repository","https://github.com/stackSentinel-32/lncRNA-Alzheimers-Biomarkers")
try:
    render()
except (OSError, ValueError, KeyError, ImportError) as exc:
    st.error(f"Research artifact unavailable: {exc}")
