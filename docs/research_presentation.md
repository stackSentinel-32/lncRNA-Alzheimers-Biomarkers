# Research presentation | extended speaker source

## 1. Can a blood array measure the same RNA twice?

[01_workflow](../manuscript/figures/01_workflow.pdf)

**Presenter notes.** Follow the blood branch from sequence mapping to replication, and the brain branch from integer counts to coding partners.

## 2. How tissue determines inference

**Presenter notes.** Only discovery blood entered model training. This distinction determines what each subsequent result can establish.

## 3. Four cohorts answer different questions

[02_cohorts](../manuscript/figures/02_cohorts.pdf)

**Presenter notes.** Point to the three analysis groups.

## 4. Eligibility and independence

**Presenter notes.** Count 273 discovery profiles for prediction. The 587-profile external series appears only in the inventory and platform audit. Repeated assays and visits prevent a count of independent people from the sum of profiles.

## 5. Sequence verification changes the feature set

[03_candidate_vs_validated](../manuscript/figures/03_candidate_vs_validated.png)

**Presenter notes.** Start at the original array measurements.

## 6. Validation rule and coverage

**Presenter notes.** A validated forward 50-mer must map uniquely to a lncRNA gene under the prespecified screen. This retained 605 probes covering 572 genes. A symbol match alone would admit ambiguous measurements.

## 7. Discovery did not lead to replication

[04_GSE63061_volcano](../manuscript/figures/04_GSE63061_volcano.png)

**Presenter notes.** Show the discovery volcano plot.

## 8. What failed the replication rule

**Presenter notes.** Three probes passed BH correction. Of these, two could not be measured equivalently in replication. The MIR29B2CHG probe retained its direction but missed the directional replication threshold.

## 9. Coding partners in brain provide tissue context

[05_pathway_enrichment](../manuscript/figures/05_pathway_enrichment.png)

**Presenter notes.** Explain that the enrichment figure comes from bulk brain.

## 10. From partners to pathways

**Presenter notes.** Direction-specific coding partners had to persist in both QC fits. Testing against all 16,799 measurable coding genes preserves the experimental universe. No selected blood candidate supplied a sufficiently large list.

## 11. An internal test of the selection procedure

[06_roc_lncrna_only](../manuscript/figures/06_roc_lncrna_only.png)

**Presenter notes.** Trace one outer test fold.

## 12. What ROC-AUC measures

**Presenter notes.** Its chips remain outside every inner training fold and tuning decision. The procedure correctly classified 87 AD and 86 controls. The ROC plot compares candidate families; the pooled nested selection ROC-AUC was 0.7017.

## 13. Repeated tuning did not justify replacement

[07_optimization](../manuscript/figures/07_optimization.pdf)

**Presenter notes.** Compare paired results within each seed.

## 14. The decision to retain V1

**Presenter notes.** V2 fell below the original selection procedure on both. The focused forest search changed direction across seeds. Repeatedly searching the same participants can reward noise. V1 remained the official frozen estimator.

## 15. Importance depends on the question

[08a_shap_global](../manuscript/figures/08a_shap_global.png)

**Presenter notes.** Show both panels.

## 16. Why model importance differs

**Presenter notes.** SHAP explains the frozen model on discovery observations. Permutation importance measures loss on held-out folds after an independent training fit. MIR29B2CHG leads on both measures, yet its intensity also varies by collection center.

## 17. Selection stability depends on the split

[09_feature_stability](../manuscript/figures/09_feature_stability.png)

**Presenter notes.** The two unnamed probes appeared in every historical chip fold.

## 18. Center sensitivity

**Presenter notes.** Their correlation approached 0.895 and they appeared in only one and two center folds. This combination cautions against attributing a distinct biological mechanism to each probe.

## 19. The next experiment is assay calibration

[10_transfer](../manuscript/figures/10_transfer.pdf)

**Presenter notes.** All five external sequences match.

## 20. Before independent evaluation

**Presenter notes.** Comparable numerical measurements still require calibration materials, detection evidence and donor linkage. Independent review must address the earlier snippet exposure. Close with the value of learning exactly where transfer breaks down.
