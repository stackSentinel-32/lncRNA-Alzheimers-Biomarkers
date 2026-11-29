"""Stage 16C discovery-only explanations. Run from the repository root as a module."""
import json
import subprocess
from io import BytesIO

import joblib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.stats as st
import seaborn as sns
import shap
from sklearn.base import clone
from sklearn.metrics import roc_auc_score

from scripts.ml.model_comparison import discovery
from scripts.stage16_compatibility import ROOT, OUT, EXPECTED, sha
from scripts.stage16_equivalence import selected_values

FIG = ROOT / "outputs/figures/stage16/explainability"
MODEL = ROOT / "outputs/models/stage15_development_model.joblib"
OPT = "0e6a8af82d435972080a494136a36ac9bc918c65"
RF = "743a998f8a37812b698e59696ec4e072e0f26071"
GENES = dict(zip(["ILMN_1855278","ILMN_1859787","ILMN_1907042","ILMN_3200414","ILMN_3297577"],
                 ["ENSG00000231721","ENSG00000267394","ENSG00000203709","ENSG00000304921","ENSG00000303192"]))


def _commit_exists(commit):
    return subprocess.run(["git", "cat-file", "-e", f"{commit}^{{commit}}"], cwd=ROOT, capture_output=True).returncode == 0


def historical(commit, directory, name):
    if not _commit_exists(commit):
        raise FileNotFoundError(
            f"Local Stage 15 experimental commit {commit[:7]} is not present in this sanitized checkout; "
            "full historical branch regeneration requires the local research repository."
        )
    path = f"outputs/experiments/stage15_{directory}/{name}.csv"
    return pd.read_csv(BytesIO(subprocess.check_output(["git","show",f"{commit}:{path}"],cwd=ROOT)))


def savefig(name):
    plt.savefig(FIG / f"{name}.png", dpi=145, bbox_inches="tight")
    plt.close()


def frozen():
    assert sha(MODEL) == EXPECTED
    model = joblib.load(MODEL)
    audit = json.loads((OUT/"frozen_model_audit.json").read_text())
    assert model.feature_names_in_.tolist() == audit["ordered_inputs"]
    assert model[:-1].get_feature_names_out().tolist() == audit["selected"] == list(GENES)
    assert model.classes_.tolist() == [0,1] and model["model"].get_params() == audit["forest"]
    for values, field in [(model["impute_encode"].named_transformers_["numeric"]["imputer"].statistics_, "imputation"),
                          (model["low_variance"].get_support(),"variance_mask"),(model["scale"].mean_,"means"),
                          (model["scale"].scale_,"scales"),(model["select"].get_support(),"selection")]:
        np.testing.assert_array_equal(values,audit[field])
    return model


def permutation_rows(model, X, y, chip, folds, repeats=20):
    if not (X.index.equals(y.index) and X.index.equals(chip.index) and X.index.equals(folds.index)):
        raise ValueError("Sample order differs")
    rows = []
    for fold in sorted(folds.unique()):
        test = folds == fold
        if set(chip[test]) & set(chip[~test]):
            raise ValueError("Chip spans training and held-out sets")
        fit = clone(model).fit(X.loc[~test], y.loc[~test])
        transformed = fit[:-1].transform(X[test])
        names = fit[:-1].get_feature_names_out()
        forest = fit["model"]
        baseline = roc_auc_score(y[test],forest.predict_proba(transformed)[:,1])
        blocks = chip[test].groupby(chip[test]).indices.values()
        rng = np.random.default_rng(42 + int(fold))
        for scheme in ["unrestricted","within_chip"]:
            differences = {n:[] for n in names}
            for _ in range(repeats):
                idx = rng.permutation(len(transformed))
                if scheme == "within_chip":
                    for indices in blocks:
                        idx[indices] = rng.permutation(indices)
                for j, name in enumerate(names):
                    perm = transformed.copy()
                    perm[:,j] = transformed[idx,j]
                    differences[name].append(baseline-roc_auc_score(y[test],forest.predict_proba(perm)[:,1]))
            for name in X.columns:
                v = differences.get(name,[0.]*repeats)
                rows.append(dict(fold=fold,probe=name,scheme=scheme,selected=name in differences,
                                 heldout_n=int(test.sum()),baseline_auc=baseline,mean_drop=np.mean(v),
                                 repeat_sd=np.std(v,ddof=1),min_drop=min(v),max_drop=max(v)))
    return pd.DataFrame(rows)


def stability():
    stable_path = OUT / "probe_selection_stability.csv"
    if not (_commit_exists(OPT) and _commit_exists(RF)):
        if not stable_path.is_file():
            raise FileNotFoundError(
                "Stage 15 experimental commits (0e6a8af, 743a998) and precomputed probe_selection_stability.csv are absent."
            )
        stable = pd.read_csv(stable_path)
        checked = stable.query("mode=='chip' and seed in [42,137] and selector=='anova_f' and k==5")
        counts = checked.groupby("probe").selection_count.sum().reindex(GENES)
        assert counts.tolist() == [2, 9, 9, 10, 10]
        return counts
    hist = historical(OPT,"final_optimization","feature_stability")
    keys = ["mode","seed","selector","k","n_folds"]
    grid = hist[keys].drop_duplicates().merge(pd.DataFrame(dict(probe=list(GENES))),how="cross")
    stable = grid.merge(hist[keys+["probe","selection_count"]],on=keys+["probe"],how="left").fillna({"selection_count":0})
    stable["selection_count"] = stable.selection_count.astype(int)
    panels = historical(RF,"rf_tuning","fold_panels")
    counts = panels.query("mode=='chip' and model=='v1_fixed'").groupby("probe").size().reindex(GENES)
    assert counts.tolist() == [2,9,9,10,10]
    checked = stable.query("mode=='chip' and seed in [42,137] and selector=='anova_f' and k==5")
    np.testing.assert_array_equal(checked.groupby("probe").selection_count.sum().reindex(GENES),counts)
    stable.to_csv(stable_path,index=False)
    return counts


def explain(model,X):
    z = model[:-1].transform(X)
    names = list(GENES)
    np.testing.assert_array_equal(z,selected_values(X[names],model))
    explainer = shap.TreeExplainer(model["model"],feature_perturbation="tree_path_dependent")
    explanation = explainer(z)[:,:,1]
    explanation.feature_names = names
    prob = model.predict_proba(X)[:,1]
    error = np.max(abs(explanation.base_values + explanation.values.sum(axis=1) - prob))
    assert explanation.shape == (len(X),5) and error < 1e-10
    interaction = explainer.shap_interaction_values(z)[:,:,:,1]
    np.testing.assert_allclose(interaction.sum(axis=2),explanation.values,atol=1e-10)
    return explanation, interaction, prob, error


def run():
    FIG.mkdir(parents=True,exist_ok=True)
    data, chip = discovery()
    X,y = data["X_lncrna"],data["y"]
    model = frozen()
    names = list(GENES)
    manifest = data["feature_manifest"].set_index("feature_id")
    assert manifest.loc[names,"gene_id"].to_dict() == GENES
    exp, interaction, prob, error = explain(model,X)
    v = exp.values
    forest = model["model"]
    mdi = pd.DataFrame(dict(probe=names,gene=list(GENES.values()),importance=forest.feature_importances_,
                            tree_sd=np.std([t.feature_importances_ for t in forest.estimators_],axis=0,ddof=1)))
    mdi["rank"] = mdi.importance.rank(ascending=False).astype(int)
    mdi.to_csv(OUT/"frozen_model_feature_importance.csv",index=False)
    importance = pd.DataFrame(dict(probe=names,mean_abs_shap=abs(v).mean(axis=0),base_ad=exp.base_values[0],
                                   max_additivity_error=error,shap_version=shap.__version__))
    importance.to_csv(OUT/"shap_feature_importance.csv",index=False)
    np.random.seed(42)
    shap.plots.beeswarm(exp,show=False)
    savefig("shap_beeswarm")
    shap.plots.bar(exp,show=False)
    savefig("shap_global")
    for quantile in [.1,.5,.9]:
        i = int(np.argsort(prob,kind="stable")[round((len(X)-1)*quantile)])
        shap.plots.waterfall(exp[i],show=False)
        plt.title(f"Discovery {X.index[i]} | score percentile {quantile:.0%}",loc="left")
        savefig(f"waterfall_{quantile}")
    heat = np.abs(interaction).mean(axis=0)
    sns.heatmap(heat,xticklabels=names,yticklabels=names,annot=True,fmt=".3f")
    plt.title("Mean absolute AD probability interaction | diagonal = main effect")
    savefig("shap_interactions")
    corr = X[names].corr(method="spearman")
    sns.heatmap(corr,annot=True,fmt=".2f",center=0,vmin=-1,vmax=1,cmap="vlag")
    savefig("probe_correlation")
    rel = []
    fig,axs = plt.subplots(1,5,figsize=(16,4))
    for j,n in enumerate(names):
        sns.boxplot(x=y.map({0:"Control",1:"AD"}),y=X[n],ax=axs[j],color="lightblue")
        axs[j].set(xlabel="",ylabel="Normalized intensity" if j==0 else "",title=n)
    savefig("expression_distribution")
    for j,n in enumerate(names):
        fig,ax = plt.subplots(1,2,figsize=(10,3.5))
        ax[0].scatter(X[n],v[:,j],s=10,alpha=.55)
        ax[0].set(xlabel="Normalized probe intensity",ylabel="SHAP contribution to AD probability")
        grid = np.quantile(X[n],np.linspace(.05,.95,25))
        ice = []
        for level in grid:
            frame = X[names].copy()
            frame[n] = np.float32(level)
            ice.append(forest.predict_proba(selected_values(frame,model))[:,1])
        ice = np.array(ice)
        ax[1].plot(grid,ice[:,::12],color="grey",alpha=.18)
        ax[1].plot(grid,ice.mean(axis=1),color="navy",label="Partial dependence")
        ax[1].set(xlabel="Normalized probe intensity",ylabel="Model AD probability")
        ax[1].legend()
        fig.suptitle(f"{n} | frozen model on discovery samples")
        savefig("dependence_"+n)
        rel.append(dict(probe=n,shap_expression_rho=st.spearmanr(X[n],v[:,j]).statistic,
                        pdp_high_minus_low=ice[-1].mean()-ice[0].mean(),max_abs_other_rho=corr[n].drop(n).abs().max()))
    pd.DataFrame(rel).to_csv(OUT/"prediction_relationships.csv",index=False)
    folds = pd.read_csv(ROOT/"outputs/tables/stage15/oof_lncrna_only_random_forest.csv",index_col="sample_id").loc[X.index]
    np.testing.assert_array_equal(folds.chip.astype(str),chip)
    np.testing.assert_array_equal(folds.true_label,y)
    rows = permutation_rows(model,X,y,chip,folds.outer_fold)
    rows.to_csv(OUT/"heldout_permutation_importance.csv",index=False)
    top = rows.query("selected").probe.unique()
    mean = rows[rows.probe.isin(top)].groupby(["probe","scheme"]).mean_drop.mean().unstack()
    mean.sort_values("unrestricted").plot.barh(figsize=(7,5))
    plt.xlabel("Mean held-out ROC-AUC drop across five folds")
    savefig("heldout_permutation")
    counts = stability()
    counts.plot.barh(color="teal")
    plt.xlabel("Chip-separated training folds selecting probe (of 10)")
    savefig("feature_stability")
    meta = data["metadata"].copy()
    meta["chip"] = chip
    titles = pd.read_csv(ROOT/"data/interim/GSE63061/metadata.csv",index_col="sample_id").loc[X.index,"title"]
    meta["array_position"] = titles.str.split("_").str[-1]
    records = []
    for j,n in enumerate(names):
        for outcome, response in [("expression",X[n]),("SHAP",pd.Series(v[:,j],index=X.index))]:
            for field in ["batch","chip","sex","age","array_position"]:
                pair = pd.DataFrame({"x":meta[field],"y":response}).dropna()
                if field=="age":
                    result = st.spearmanr(pair.x,pair.y)
                    effect = result.statistic
                else:
                    groups = [g.y for _,g in pair.groupby("x")]
                    result = st.kruskal(*groups)
                    effect = (result.statistic-len(groups)+1)/(len(pair)-len(groups))
                records.append(dict(probe=n,response=outcome,variable=field,n=len(pair),levels=pair.x.nunique(),
                                    statistic=result.statistic,p=result.pvalue,effect=effect,missing_readings=int(X[n].isna().sum())))
    technical = pd.DataFrame(records)
    technical["q"] = st.false_discovery_control(technical.p)
    technical.to_csv(OUT/"technical_confounding_analysis.csv",index=False)
    sns.heatmap(technical.pivot(index=["response","probe"],columns="variable",values="q").map(lambda q:-np.log10(q)),
                cmap="viridis",cbar_kws={"label":"-log10(BH q)"})
    savefig("technical_confounding")
    assert sha(MODEL)==EXPECTED


if __name__=="__main__":
    run()
