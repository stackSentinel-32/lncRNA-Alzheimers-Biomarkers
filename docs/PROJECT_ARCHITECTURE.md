# Research architecture

~~~mermaid
flowchart TD
 GEO[GEO inventory and original labels] --> QC[Assay-specific QC and sample alignment]
 QC --> A[Blood sequence and biotype verification]
 QC --> B[Brain integer counts and Entrez crosswalk]
 A --> DE[Adjusted probe DE and exact-sequence replication]
 B --> BD[Brain count DE]
 B --> C[Adjusted co-expression and severe-QC sensitivity]
 C --> E[Measured coding background and global pathway FDR]
 A --> O[Outer chip-separated split]
 O --> I[Outer training chips: inner grouped CV]
 I --> P[Fit imputation, scaling and F-test on inner training]
 P --> S[Select family and parameters by inner AUC]
 S --> R[Refit on outer training chips]
 R --> H[Predict untouched outer chips once]
 H --> M[Pooled internal metrics]
 A --> F[Repeat selection on full discovery and freeze forest]
 F --> X[Discovery SHAP and assay audit]
 X --> G[External gate BLOCKED_NORMALIZATION]
 DE --> Z[Research interpretation]
 BD --> Z
 E --> Z
 M --> Z
 G --> Z
~~~
