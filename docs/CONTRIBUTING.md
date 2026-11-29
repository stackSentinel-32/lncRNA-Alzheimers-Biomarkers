# Citation, attribution, and licensing review

## Citations and third-party data attribution

- **GEO source cohorts:** Cite the original accession records `GSE63061`, `GSE63060`, `GSE125583`, and `GSE140829` using [references.bib](../manuscript/references.bib). Under the [NCBI GEO disclaimer](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html), NCBI places no distribution restriction of its own while reserving potential submitter and manufacturer rights.
- **Reactome (CC0 1.0):** Pathway enrichment rows retained in `dashboard/data/terms.csv` from `NCBI2Reactome_Homo_sapiens.tsv.gz` are dedicated under the [Reactome CC0 1.0 Public Domain Dedication](https://reactome.org/license) (pathway graphics CC BY 4.0; Reactome software Apache 2.0).
- **Gene Ontology (CC BY 4.0):** GO Biological Process enrichment rows retained in `dashboard/data/terms.csv` (`outputs/tables/stage12/GO_BP_significant.csv.gz`) are used and distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) per the [Gene Ontology Consortium license and citation policy](https://geneontology.org/page/use-and-license), with attribution to the Gene Ontology Consortium, provenance in `dashboard/data/manifest.json`, and no warranty of any kind.
- **GENCODE (Open Access):** Reference annotations use pinned GENCODE Release 50 (Ensembl 116) and UCSC GENCODE v44 snapshot (`wgEncodeGencodeCompV44`) under [GENCODE open access](https://www.gencodegenes.org/pages/data_access).
- **KEGG (Omitted from new public deliverables):** KEGG terms (`kegg.jp/kegg/legal.html`) are intentionally excluded from `dashboard/data/terms.csv` and `manuscript/figures/05_pathway_enrichment.png` because outside service operation or data redistribution requires a KEGG academic service provider or commercial license.
- **Software acknowledgments:** NumPy, pandas, SciPy, statsmodels, PyDESeq2, scikit-learn, SHAP, PyArrow, Matplotlib, and Streamlit.

## Contributor attribution

Git history on `main` (`852af26`) and the Stage 16–18 work record commits from:

- **Piyush Madheshiya** (`piyushsmmadheshiya08@gmail.com`)
- **Sarthak Garg** (`sarthakgarg608@gmail.com`)
- **Vivek Tirumalasetty** (`vivek.tirumalasetty@gmail.com`)

Owner review draft: each contributor should confirm name, affiliation, ORCID if available, CRediT role (data curation, methodology, software, validation, visualization, writing), approval, and author order. Git commit counts do not by themselves determine manuscript authorship.

## Owner-review licensing recommendation (pending approval)

No repository-wide `LICENSE` file is included in this branch because choosing a license requires explicit approval from the repository owner and contributors. For subsequent owner review, we recommend:

1. **Software and scripts:** Adopt **MIT** or **BSD-3-Clause** for original Python/R/C++ source code and tests (`app.py`, `dashboard/`, `scripts/`, `tests/`), subject to contributor sign-off.
2. **Documentation, manuscript, and original figures:** Adopt **CC BY 4.0** for original authored prose, slides, and aggregate visual assets (`docs/`, `manuscript/`), explicitly excluding third-party datasets and any third-party figures/tables.
3. **Unresolved permissions remaining:** Root repository `LICENSE`, contributor publication sign-off, GEO/Illumina 50-mer probe-sequence table permissions (excluded from this sanitized branch), standalone frozen model weight redistribution, and separate steward remediation of pre-existing `origin/main` (`852af26`) Stage 15 `oof_*.csv` and Stage 13 KEGG files.
