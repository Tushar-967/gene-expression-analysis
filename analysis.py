from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests

ROOT=Path(__file__).resolve().parent
DATA=ROOT/"data"
OUT=ROOT/"results"
OUT.mkdir(exist_ok=True)

def main():
    ep, mp = DATA/"expression_matrix.csv", DATA/"sample_metadata.csv"
    if not ep.exists() or not mp.exists():
        sys.exit("Missing input files. Follow README.md to add expression_matrix.csv and sample_metadata.csv.")
    expr=pd.read_csv(ep)
    meta=pd.read_csv(mp)
    if "gene_id" not in expr.columns:
        raise ValueError("Expression matrix needs a gene_id column.")
    if not {"sample_id","group"}.issubset(meta.columns):
        raise ValueError("Metadata needs sample_id and group columns.")
    expr=expr.drop_duplicates("gene_id").set_index("gene_id")
    meta=meta.dropna(subset=["sample_id","group"]).copy()
    meta["sample_id"]=meta["sample_id"].astype(str)
    common=[s for s in meta.sample_id if s in expr.columns]
    if len(common)<4: raise ValueError("Need at least 4 matching samples; check sample IDs.")
    meta=meta[meta.sample_id.isin(common)]
    expr=expr[common].apply(pd.to_numeric,errors="coerce").dropna(axis=0)
    groups=list(meta.group.astype(str).unique())
    if len(groups)!=2: raise ValueError(f"Expected exactly 2 groups, found {groups}")
    g1,g2=groups
    ids1=meta.loc[meta.group.astype(str)==g1,"sample_id"].tolist()
    ids2=meta.loc[meta.group.astype(str)==g2,"sample_id"].tolist()
    if min(len(ids1),len(ids2))<2: raise ValueError("Each group needs at least 2 samples.")
    a,b=expr[ids1],expr[ids2]
    p=[]
    for gene in expr.index:
        p.append(ttest_ind(a.loc[gene],b.loc[gene],equal_var=False,nan_policy="omit").pvalue)
    res=pd.DataFrame({"gene_id":expr.index,f"mean_{g1}":a.mean(axis=1).values,
      f"mean_{g2}":b.mean(axis=1).values,
      "mean_difference_group2_minus_group1":(b.mean(axis=1)-a.mean(axis=1)).values,"p_value":p})
    res["adjusted_p_value"]=multipletests(res.p_value.fillna(1),method="fdr_bh")[1]
    res["significant_fdr_0_05"]=res.adjusted_p_value<0.05
    res=res.sort_values("adjusted_p_value")
    res.to_csv(OUT/"differential_expression_results.csv",index=False)
    plot=res.dropna(subset=["p_value"]).copy()
    plot["minus_log10_p"]=-np.log10(plot.p_value.clip(lower=1e-300))
    plt.figure(figsize=(9,6)); plt.scatter(plot.mean_difference_group2_minus_group1,plot.minus_log10_p,s=12,alpha=.65)
    plt.xlabel(f"Mean expression difference ({g2} - {g1})"); plt.ylabel("-log10(p-value)")
    plt.title("Gene expression comparison"); plt.tight_layout()
    plt.savefig(OUT/"expression_difference_plot.png",dpi=180); plt.close()
    top=res.head(min(30,len(res))); heat=expr.loc[top.gene_id]
    plt.figure(figsize=(10,7)); sns.heatmap(heat,cmap="vlag",center=float(np.nanmean(heat.values)))
    plt.title("Top genes by adjusted p-value (exploratory)"); plt.xlabel("Samples"); plt.ylabel("Gene ID")
    plt.tight_layout(); plt.savefig(OUT/"top_genes_heatmap.png",dpi=180); plt.close()
    summary=f"""# Analysis summary

- Samples analyzed: {len(common)}
- Group 1: {g1} (n={len(ids1)})
- Group 2: {g2} (n={len(ids2)})
- Genes tested: {len(res)}
- Genes with adjusted p-value < 0.05: {int(res.significant_fdr_0_05.sum())}

These are associations, not proof of causation. Check confounders such as age, sex,
tissue type, treatment, and batch. This Welch-test workflow is for normalized/log-
transformed continuous expression values, not raw RNA-seq counts.
"""
    (OUT/"summary.md").write_text(summary,encoding="utf-8")
    print("Done. Open the results/ folder.")
if __name__=="__main__": main()
