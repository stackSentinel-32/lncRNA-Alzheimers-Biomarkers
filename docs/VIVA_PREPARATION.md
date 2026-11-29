# Viva preparation

**1. What clinical question was studied?**

Whether blood expression differs between existing AD cases and controls, and whether discovery measurements discriminate those groups internally.

**2. Can this predict future dementia?**

The analysis uses cross-sectional labels. Progression would require longitudinal endpoints.

**3. What is a lncRNA?**

A long RNA annotated as non-protein-coding. Annotation alone does not establish its function.

**4. Why use blood?**

It is accessible, and the archived arrays permit a separate assay-coverage and replication study.

**5. Why use brain?**

Fusiform-gyrus counts supply tissue-specific biological context for differential expression and co-expression.

**6. Why count profiles rather than patients?**

Accessions identify assays. Visits, aliquots and shared donors can contribute multiple profiles.

**7. Why 273 ML samples?**

139 AD and 134 controls were eligible in discovery after excluding MCI and unknown labels.

**8. How do the two assay types differ?**

Microarrays report hybridization intensities for designed probes; RNA-seq supplies sequencing counts assigned to genes.

**9. Why preserve raw counts?**

Count models rely on integer sampling variability. Processed intensities have different units.

**10. Why inspect PCA?**

Leading axes reveal structure associated with center or chip that can complicate interpretation.

**11. What does normalization achieve?**

It reduces systematic measurement variation under assay-specific assumptions. Identical units across cohorts still require evidence.

**12. What is a probe?**

A short sequence designed to bind complementary material. Its sequence determines plausible targets.

**13. Why avoid symbol-only mapping?**

Historical names and aliases can refer to obsolete or ambiguous measurements.

**14. How was specificity defined?**

A forward exact transcript match with one lncRNA gene within two substitutions across the screened transcriptome.

**15. Why keep probes separately?**

Different probes at one gene may measure different transcripts or move in opposite directions.

**16. Why OLS for blood?**

The deposited values were processed intensities. The prespecified fallback used covariate adjustment and chip-clustered errors.

**17. Why PyDESeq2 for brain?**

The source supplied genuine counts suitable for negative-binomial modeling.

**18. What does FDR control?**

The expected false-discovery proportion over the declared family under the procedure's assumptions.

**19. What counts as replication?**

The discovery finding must have an eligible matched assay, concordant effect and directional statistical support.

**20. Why did the three hits miss replication?**

Two lacked an equivalent assay; MIR29B2CHG missed the directional q threshold.

**21. Why residualize expression?**

Removing diagnosis, age and sex reduces correlations induced by these measured shared covariates.

**22. What can still drive co-expression?**

Unmeasured cell proportions, batch and tissue quality can induce shared variation.

**23. Why separate partner signs?**

Positive and negative associations encode different expression patterns and can implicate different gene sets.

**24. Why use measured coding genes as background?**

Only genes eligible to enter the foreground could have contributed observed partners.

**25. Can pathway enrichment establish regulation?**

It quantifies overrepresentation in selected partners. Perturbation would be needed to establish regulation.

**26. Why did no frozen candidate yield an eligible list?**

Only LINC-PINT had a supported brain crosswalk and just two partners passed the strong-edge rule.

**27. Why random forest rather than deep learning?**

The prespecified family search selected the forest on full discovery. The small sample size limits credible high-capacity comparisons.

**28. Why fit imputation in training folds?**

Held-out distribution information can affect fitted preprocessing and bias evaluation.

**29. Why group physical chips?**

Samples processed together may share technical signals that could otherwise span training and testing.

**30. Why use nested CV?**

Inner folds select model settings; outer chips evaluate that selection procedure.

**31. What does ROC-AUC measure?**

Ranking discrimination across thresholds. The observed 0.7017 is not classification accuracy.

**32. What is accuracy here?**

At threshold 0.5 the procedure classified 173 of 273 correctly, approximately 63.37%.

**33. What does PR-AUC add?**

It describes the precision-recall tradeoff for AD as the positive class and depends on prevalence.

**34. What does Brier score measure?**

Mean squared probability error against binary labels; lower is better. It does not by itself prove calibration.

**35. Why retain V1?**

The exploratory improvements varied across seeds and centers and did not satisfy advancement criteria.

**36. Does SHAP prove causation?**

SHAP allocates a fitted prediction among its input features. It cannot identify causal biology.

**37. What does permutation measure?**

The held-out AUC drop when one input is shuffled. Unselected inputs contribute zero for that fold.

**38. What limits the unnamed probes?**

High correlation and weaker center-fold stability complicate attribution.

**39. Why is center association concerning?**

Differences in handling or case mix can produce predictive signals whose magnitude changes elsewhere.

**40. Can missing external probes be median-imputed?**

Structural absence removes an assay for the entire cohort; sporadic missing-reading imputation cannot validate that transfer.

**41. Why are exact sequences insufficient?**

Different preprocessing scales can move the same sample across learned tree thresholds.

**42. What permits Stage 16B?**

A validated measurement bridge, assay-quality evidence, donor linkage, independent blinding adjudication, locked protocol and owner authorization.

**43. What did the negative findings contribute?**

They narrow plausible transfer claims and identify specific experiments needed before external evaluation.
