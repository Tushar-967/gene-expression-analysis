# Gene Expression Analysis in Healthy and Diseased Samples

## Project goal
Analyze a **real public gene-expression dataset** to compare two biological groups, correct for multiple statistical tests, make plots, and discuss limitations.

**This is a reusable pipeline, not a report of completed biological findings.** Add a real dataset before running it; the example rows below are format examples, not real data.

## Research question
Which genes show different expression levels between healthy samples and disease samples in the selected public study?

## Dataset
Use [NCBI Gene Expression Omnibus (GEO)](https://www.ncbi.nlm.nih.gov/geo/). Choose a study with clearly documented control and disease groups. Read its Summary, Overall design, sample descriptions, and data-processing details. You may explore [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778), but verify that its design and files fit your question before selecting it. Record the accession, organism, group definitions, sample counts, and download date.

## Input files

### `data/expression_matrix.csv`
One row per gene, one column per sample. First column must be `gene_id`.

```csv
gene_id,SAMPLE_1,SAMPLE_2,SAMPLE_3,SAMPLE_4
GENE_A,5.2,5.5,4.9,7.1
GENE_B,8.0,7.8,8.2,6.4
```

The values above are fictional format examples only. Replace them with expression values from the real selected study.

### `data/sample_metadata.csv`
Sample IDs must match expression-matrix column names exactly.

```csv
sample_id,group
SAMPLE_1,Healthy
SAMPLE_2,Healthy
SAMPLE_3,Disease
SAMPLE_4,Disease
```

Use actual sample labels from the study. This starter analysis expects exactly two groups and at least two samples per group.

## Run on Windows with VS Code

```powershell
py -3.11 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python analysis.py
```

## What the script does
1. Checks input columns and matching sample IDs.
2. Compares group means for each gene.
3. Uses Welch's two-sample t-test.
4. Applies Benjamini-Hochberg false-discovery-rate correction.
5. Saves a CSV table, an exploratory expression-difference plot, a heatmap, and a summary.

Outputs are written to `results/`:
- `differential_expression_results.csv`
- `expression_difference_plot.png`
- `top_genes_heatmap.png`
- `summary.md`

The plot uses mean expression difference as its horizontal axis, not log2 fold change.

## Important statistical note
This pipeline is for suitable normalized/log-transformed continuous expression values. **Do not run it directly on raw RNA-seq counts.** For raw counts, use a count-based workflow such as DESeq2 or edgeR. This starter script also does not model covariates, paired samples, or complex study designs.

## Interpretation and limitations
An adjusted p-value below 0.05 is a common exploratory threshold, not proof that a gene causes disease. Discuss sample size, data quality, normalization, and possible confounders such as age, sex, tissue type, treatment, and batch effects where the metadata allows it.

## Submission checklist
- [ ] Public dataset accession and source link
- [ ] Verified group labels and sample counts
- [ ] Input files prepared from the real study
- [ ] Script run successfully
- [ ] Results and figures checked
- [ ] Biological interpretation, limitations, and confounders documented
- [ ] Public GitHub repository created
