# lncSignal-AD: Sequence-resolved blood lncRNA discovery, prediction and assay transferability in Alzheimer’s disease

## Structured abstract

**Background.** Blood microarrays offer an accessible source of Alzheimer’s disease (AD) biomarker candidates, but a gene name alone cannot establish that two assays measure the same RNA.

**Methods.** We verified probe sequences, estimated covariate-adjusted expression differences in two blood cohorts and examined co-expression in a separate fusiform-gyrus RNA-seq cohort. We evaluated model selection on 273 discovery blood profiles using nested physical-chip-separated cross-validation, then examined the frozen estimator and its compatibility with other assays.

**Results.** Three of 605 discovery probes met a 5% false-discovery threshold; none met the replication criterion. The lncRNA model-selection procedure achieved ROC-AUC 0.7017 (chip-bootstrap interval 0.6391–0.7601), PR-AUC 0.6967 and balanced accuracy 0.6338. The final forest retained five probes. MIR29B2CHG contributed most to prediction, while LINC-PINT had the clearest published association with AD brain pathology. No candidate supplied an eligible brain pathway list. All five selected sequences were represented on the proposed external platform, but numerical assay equivalence remained unresolved.

**Conclusion.** The discovery cohort supports modest internal discrimination and a sequence-resolved candidate panel. Its diagnostic performance in independent participants is unknown.

**Keywords** Alzheimer’s disease, long noncoding RNA, whole blood, fusiform gyrus, nested cross-validation, probe specificity

## Introduction

A blood expression difference can arise from disease, changing cell proportions or technical variation. A classifier can also exploit a combination of weak signals that fail to replicate individually. Evaluating these possibilities requires accounting for the measurement underlying each gene label and identifying the population in which prediction was evaluated.

## Related work

The original AddNeuroMed blood study examined expression in related array batches [1]. Human neuropathology research associated variation at LINC-PINT with vascular amyloid and splice usage [2]. These observations motivate separate questions about peripheral prediction and tissue biology. TRIPOD+AI informed the separation of development from evaluation [3]. REMARK, originally developed for prognostic tumor markers, informed reporting of specimen selection, assay identity and missing measurements [4].

## Research objectives

We asked whether sequence-resolved blood probes show reproducible case-control differences, whether their combined measurements discriminate AD internally, and whether the selected assays can be carried into an independent cohort. A separate brain analysis tested whether coding-gene associations or pathway results could contextualize the blood candidates.

## Materials and methods

Public GEO series matrices and platform annotations were available locally. We retained original sample labels, checked sample keys and array orientation, and kept blood microarrays and postmortem brain counts separate. Processed blood intensities were preserved on their deposited scales. QC assessed sample distributions, missingness, variance, principal components, center and physical chip. Primary analyses retained eligible flagged samples; sensitivity analyses used predefined exclusions.

We aligned measured 50-mers to the GENCODE v50 transcriptome (Ensembl 116). A validated blood probe required a forward exact match and a unique lncRNA gene within two substitutions across both orientations, without unresolved annotation conflict. Brain RNA-seq used Entrez IDs with evidence-graded NCBI/GENCODE crosswalks. We retained individual probes and distinguished unmatched measurements from tested null results.

Blood DE used probe-wise linear regression with diagnosis, centered age, sex and collection-center proxy, with chip-clustered standard errors. Brain DE used PyDESeq2 on integer counts with age and sex adjustment, after requiring at least ten counts in ten samples. Benjamini–Hochberg correction was applied within cohort and fit to valid tests. Replication required an eligible identical sequence, a significant discovery result and concordant direction with directional FDR control.

For brain associations, whole-transcriptome positive-count size factors preceded log2(1 + normalized count) and residualization on diagnosis, age and sex. Partial Pearson correlations used residual degrees of freedom and global BH across every lncRNA–coding pair in each fit. Enrichment used same-direction edges with both q<.05 and both absolute correlations at least .75. Positive and negative lists of at least ten genes were tested separately against 16,799 measured coding genes. One-sided hypergeometric tests used terms of size 10–500 and database-wide multiplicity correction.

Discovery prediction compared demographic, lncRNA and combined features. Within each training partition we fitted imputation, categorical encoding where applicable, variance filtering, scaling and supervised selection. Five outer and three inner folds kept each physical chip intact. Unpenalized, L1 and elastic-net logistic regression, random forest and RBF SVM were compared. Inner mean ROC-AUC determined the lncRNA model family and settings in each outer fold. The classification threshold was fixed at .5. The same selection rule was then applied to the full discovery cohort. SHAP explained class-1 probability in this final fitted model using training-path weights. Held-out importance instead refitted independent fixed-setting pipelines inside the original outer partitions. Twenty shuffles per probe per fold were averaged, recording zero loss when training omitted the probe. The reported loss averages all five folds equally.

## Results

Discovery blood included 139 AD and 134 controls from 388 profiles after excluding 109 MCI and six unknown diagnoses. Related replication blood included 145 AD and 104 controls from 329 profiles. Brain comprised 218 AD and 70 controls with complete covariates among 289 profiles. The discovery and replication platforms supplied 605 and 1,125 validated lncRNA probes, respectively (Figures 1–3).

Three discovery probes and six replication probes passed cohort-specific FDR .05 (Figure 4). None met the complete blood replication rule. Two discovery hits lacked an equivalent replication assay; MIR29B2CHG retained direction but had directional replication q=.109. In brain, 1,067 of 2,157 valid gene tests passed FDR .05. Among 36,252,242 pairs per co-expression fit, 95.69% of primary significant edges retained direction and significance after severe-QC exclusions. GO and Reactome yielded 3,258 and 4,911 significant list–term associations respectively (Figure 5); KEGG produced 2,566 associations in the full research analysis but is excluded from public redistribution due to licence restrictions. For example, ZFAS1 was associated with RPL34 (partial r=.921). These results describe correlations within fusiform gyrus.

The primary nested selection procedure achieved ROC-AUC .7017 (chip-bootstrap interval .6391–.7601), trapezoidal PR-AUC .6967, sensitivity .6259, specificity .6418 and balanced accuracy .6338. It correctly classified 87 AD and 86 controls (173/273, 63.37%). Figure 6 shows the constituent model comparisons. The individual forest candidate’s out-of-fold ROC-AUC was .7052. The full-data selection produced a 100-tree forest with five F-test probes, maximum depth five, minimum leaf size three and balanced class weights. Its performance on future patients remains unknown.

V2 scored .6679 versus V1 .7017 on seed 42 and .6703 versus .6780 on seed 137 (Figure 7). A focused 24-configuration forest search gained .0107 AUC on one split and lost .0110 on the other; both paired intervals included zero. A later 92-configuration comparison produced mean chip AUC .6948 for advanced nested selection versus .7148 for refitted fixed V1 settings. Across four eligible held-out centers the corresponding pooled AUCs were .5315 and .5987. None met the advancement criteria; V1 remained frozen.

MIR29B2CHG contributed most by mean absolute SHAP (.0987 probability units) and mean held-out AUC loss (.0540; Figures 8a–b). Its expression also varied with collection-center proxy. The two unnamed probes, ENSG00000304921 and ENSG00000303192, had correlated expression (Spearman .895); both appeared in ten of ten historical chip folds but only one and two of four center folds respectively. ATXN7L3-AS1 appeared in nine chip folds and no center folds. LINC-PINT appeared in two chip folds, with mean held-out loss .0029 (Figure 9). Only LINC-PINT had an accepted brain crosswalk; its brain DE q=.154 and its two strong positive coding partners were TBPL1 and C3orf14. No frozen candidate supplied an eligible enrichment list.

Three selected sequences matched exactly in GSE63060 and five in GSE140829 (Figure 10). Reduced-input predictions matched the discovery pipeline exactly in the audited numerical checks. Target measurement scale, detection quality and donor independence remain unresolved. An earlier unsolicited search snippet exposed one individual diagnosis; the record was not opened or used. Independent review remains outstanding. No external outcome analysis, predictions or performance metrics were generated.

## Discussion

The candidate with the strongest model contribution differs from the candidate with the clearest prior human brain evidence. The MIR29B2CHG probe measures a long host transcript; published associations for its mature microRNAs concern different molecules. LINC-PINT provides an example where plausible biology accompanies low predictive stability. Center sensitivity and correlated probe signals limit inference about how much each measurement would contribute elsewhere.

## Limitations

Chip grouping reduces shared-array leakage, but unique sample codes do not establish unique participants. The original blood study reports 19 donors assayed in both batches and 14 passing QC in both. The overlap in the present analytic subsets is unknown. Center, age, disease status and blood-cell composition may covary. The brain series lacks measured cell fractions, batch, RNA integrity and postmortem interval for adjustment. Bulk tissue correlations can therefore reflect cellular composition.

The discovery processing header names lumi but does not specify a complete normalization recipe. The project QC assessment attributes quantile normalization to discovery; the original study describes robust spline normalization for its analysis. Equivalence of its analysis product and the deposited matrix remains unresolved. A platform overview also labels discovery v3; the accession GPL10558 and frozen audit identify HT-12 v4. We retain these discrepancies because they affect assay transfer.

Model comparisons and subsequent design decisions reused one discovery cohort. Bootstrap intervals condition on the observed chips and predictions. The center holdouts remain internal and vary in case mix. Cohort-level calibration, clinical utility, fairness, longitudinal progression and discrimination from other dementias were not established. Probe specificity in a reference transcriptome cannot prove quantitative detection, identify a causal isoform or rule out all physical cross-hybridization.

## Future work

An independent custodian should establish donor/visit linkage, provide diagnosis-free detection and batch records, and supply blinded bridge specimens spanning the discovery forest’s split ranges. Prespecify calibration tolerances, complete the independent blinding review and lock the protocol before requesting authorization for a one-time external evaluation. Orthogonal probe-specific RNA measurements and cell-composition measurements would address distinct biological uncertainties.

## Conclusion

Sequence verification permitted internal assessment of five candidate assays and identified a concrete obstacle to transfer. The evidence supports exploratory prediction in discovery blood and separate brain co-expression hypotheses. External validation remains blocked by normalization compatibility.

## Data availability

GEO accessions GSE63061, GSE63060, GSE125583 and GSE140829 identify the source studies. The manuscript package contains aggregate outputs. Individual outcomes from the proposed holdout remain sealed.

## Code availability

Analysis scripts and frozen-model provenance are in the lncSignal-AD repository. The reproducibility guide identifies the analyzed commit and historical experiment branches. This manuscript is a local draft.

## Ethics and secondary data use

This work reanalyzed deposited human research data. No new recruitment or intervention occurred. Original consent, reuse restrictions and any institutional determination for this secondary analysis require author confirmation before submission. No claim of prospective approval or exemption is made.

## References


1. Voyle et al. A Pathway Based Classification Method for Analyzing Gene Expression for Alzheimer's Disease Diagnosis. *Journal of Alzheimer's disease : JAD* (2016). [DOI](https://doi.org/10.3233/JAD-150440)

2. Reddy et al. Genome-wide analysis identifies a novel LINC-PINT splice variant associated with vascular amyloid pathology in Alzheimer's disease. *Acta neuropathologica communications* (2021). [DOI](https://doi.org/10.1186/s40478-021-01199-2)

3. Collins et al. TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods. *BMJ (Clinical research ed.)* (2024). [DOI](https://doi.org/10.1136/bmj-2023-078378)

4. McShane et al. Reporting recommendations for tumor marker prognostic studies (REMARK). *Journal of the National Cancer Institute* (2005). [DOI](https://doi.org/10.1093/jnci/dji237)

## Supplementary material

[Methods](../manuscript/supplementary_methods.md) · [Figure legends](../manuscript/figure_legends.md) · [Aggregate tables](../manuscript/tables/) · [Evidence inventory](../manuscript/evidence_traceability.csv) · [Reporting checklist](../manuscript/reporting_checklist.md) · [Reproduction](../manuscript/reproducibility_guide.md)
