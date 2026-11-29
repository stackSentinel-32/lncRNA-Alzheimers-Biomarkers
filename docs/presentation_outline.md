# Academic presentation | ten slides

## 1. Can a blood array measure the same RNA twice?

[01_workflow](../manuscript/figures/01_workflow.pdf)

**Presenter notes (30–60 seconds, including figure walkthrough).** Follow the blood branch from sequence mapping to replication, and the brain branch from integer counts to coding partners. Only discovery blood entered model training. This distinction determines what each subsequent result can establish.

**Hinglish.** Khoon aur brain ke sawal alag hain.

## 2. Four cohorts answer different questions

[02_cohorts](../manuscript/figures/02_cohorts.pdf)

**Presenter notes (30–60 seconds, including figure walkthrough).** Point to the three analysis groups. Count 273 discovery profiles for prediction. The 587-profile external series appears only in the inventory and platform audit. Repeated assays and visits prevent a count of independent people from the sum of profiles.

**Hinglish.** Profiles ginne se unique logon ki sankhya nahi milti.

## 3. Sequence verification changes the feature set

[03_candidate_vs_validated](../manuscript/figures/03_candidate_vs_validated.png)

**Presenter notes (30–60 seconds, including figure walkthrough).** Start at the original array measurements. A validated forward 50-mer must map uniquely to a lncRNA gene under the prespecified screen. This retained 605 probes covering 572 genes. A symbol match alone would admit ambiguous measurements.

**Hinglish.** Naam ke saath sequence bhi milna chahiye.

## 4. Discovery did not lead to replication

[04_GSE63061_volcano](../manuscript/figures/04_GSE63061_volcano.png)

**Presenter notes (30–60 seconds, including figure walkthrough).** Show the discovery volcano plot. Three probes passed BH correction. Of these, two could not be measured equivalently in replication. The MIR29B2CHG probe retained its direction but missed the directional replication threshold.

**Hinglish.** Discovery ka signal doosre cohort mein confirm nahi hua.

## 5. Coding partners in brain provide tissue context

[05_pathway_enrichment](../manuscript/figures/05_pathway_enrichment.png)

**Presenter notes (30–60 seconds, including figure walkthrough).** Explain that the enrichment figure comes from bulk brain. Direction-specific coding partners had to persist in both QC fits. Testing against all 16,799 measurable coding genes preserves the experimental universe. No selected blood candidate supplied a sufficiently large list.

**Hinglish.** Saath badalna causal mechanism ka saboot nahi hai.

## 6. An internal test of the selection procedure

[06_roc_lncrna_only](../manuscript/figures/06_roc_lncrna_only.png)

**Presenter notes (30–60 seconds, including figure walkthrough).** Trace one outer test fold. Its chips remain outside every inner training fold and tuning decision. The procedure correctly classified 87 AD and 86 controls. The ROC plot compares candidate families; the pooled nested selection ROC-AUC was 0.7017.

**Hinglish.** Har chip sirf ek taraf rakhi gayi.

## 7. Repeated tuning did not justify replacement

[07_optimization](../manuscript/figures/07_optimization.pdf)

**Presenter notes (30–60 seconds, including figure walkthrough).** Compare paired results within each seed. V2 fell below the original selection procedure on both. The focused forest search changed direction across seeds. Repeatedly searching the same participants can reward noise. V1 remained the official frozen estimator.

**Hinglish.** Zyada tuning se har split mein sudhaar nahi mila.

## 8. Importance depends on the question

[08a_shap_global](../manuscript/figures/08a_shap_global.png) · [08b_heldout_permutation](../manuscript/figures/08b_heldout_permutation.png)

**Presenter notes (30–60 seconds, including figure walkthrough).** Show both panels. SHAP explains the frozen model on discovery observations. Permutation importance measures loss on held-out folds after an independent training fit. MIR29B2CHG leads on both measures, yet its intensity also varies by collection center.

**Hinglish.** SHAP model ka faisla samjhata hai.

## 9. Selection stability depends on the split

[09_feature_stability](../manuscript/figures/09_feature_stability.png)

**Presenter notes (30–60 seconds, including figure walkthrough).** The two unnamed probes appeared in every historical chip fold. Their correlation approached 0.895 and they appeared in only one and two center folds. This combination cautions against attributing a distinct biological mechanism to each probe.

**Hinglish.** Center badalne par probe selection badla.

## 10. The next experiment is assay calibration

[10_transfer](../manuscript/figures/10_transfer.pdf)

**Presenter notes (30–60 seconds, including figure walkthrough).** All five external sequences match. Comparable numerical measurements still require calibration materials, detection evidence and donor linkage. Independent review must address the earlier snippet exposure. Close with the value of learning exactly where transfer breaks down.

**Hinglish.** Sequence mil gaya, scale ka saboot abhi chahiye.
