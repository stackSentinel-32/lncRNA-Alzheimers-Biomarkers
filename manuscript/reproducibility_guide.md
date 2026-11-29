# Reproducing the manuscript evidence

Use Python 3.12 from the project root to run the read-only manuscript verifier below. It checks present evidence digests, archived V1 artifacts, DE totals, and the nested procedure's held-out ROC-AUC, while reporting any intentionally excluded local-only probe-sequence tables. It does not read the external `GSE140829` series.

~~~powershell
.\.venv\Scripts\python.exe manuscript/verify.py
~~~

In the full local research repository (outside this sanitized public branch), historical comparison reports can also be inspected via `git show` using the commit-prefixed entries in `evidence_traceability.csv` (`a87a1fc`, `743a998`, `0e6a8af`); those experimental branches remain local-only and are not included in this public integration candidate. Figures 1, 2, 7 and 10 summarize the implemented design, Stage 11 sample ledger, V2 paired results and Stage 16 sequence crosswalk respectively. Figure 5 displays GO Biological Process and Reactome associations (KEGG terms omitted from public redistribution). Other figures retain the prior stage artwork. Repeated seeds reuse participants; archive ROC intervals apply to their specific estimand. The full local guarded test suite returned 449 passes, 11 safeguarded skips and two small-fold warnings before Stage 18 integration; full pipeline regeneration requires the local research checkout.
