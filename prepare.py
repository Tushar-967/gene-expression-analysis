"""Prepare the downloaded GSE52778 FPKM matrix for analysis.py.

Expected input (put in the project's data folder):
    GSE52778_All_Sample_FPKM_Matrix.txt

Creates:
    data/expression_matrix.csv
    data/sample_metadata.csv

The source file is whitespace-delimited (not comma-separated). This script
uses the four untreated replicate columns and four Dex replicate columns,
not the condition-summary FPKM columns. The comparison is untreated vs
Dexamethasone (Dex).
"""

from pathlib import Path
import sys
import pandas as pd

PROJECT_DIR = Path(__file__).resolve().parent
DATA_DIR = PROJECT_DIR / "data"
SOURCE_CANDIDATES = [
    DATA_DIR / "GSE52778_All_Sample_FPKM_Matrix.txt",
    DATA_DIR / "GSE52778_All_Sample_FPKM_Matrix.txt.gz",
    PROJECT_DIR / "GSE52778_All_Sample_FPKM_Matrix.txt",
    PROJECT_DIR / "GSE52778_All_Sample_FPKM_Matrix.txt.gz",
]

EXPRESSION_OUT = DATA_DIR / "expression_matrix.csv"
METADATA_OUT = DATA_DIR / "sample_metadata.csv"


def main():
    source = next((p for p in SOURCE_CANDIDATES if p.is_file()), None)
    if source is None:
        expected = "\n".join(f"  - {p}" for p in SOURCE_CANDIDATES)
        raise FileNotFoundError(
            "Could not find the GSE52778 source file. Put the downloaded "
            "file in the project's data folder. Checked:\n" + expected
        )

    DATA_DIR.mkdir(parents=True, exist_ok=True)
    print(f"Reading: {source}")
    # The GEO file is whitespace-delimited, not a standard tab-delimited CSV.
    df = pd.read_csv(source, sep=r"\s+", engine="python", compression="infer")
    df.columns = df.columns.astype(str).str.strip()

    if "gene_id" not in df.columns:
        raise ValueError(
            "The source file does not contain a 'gene_id' column. "
            f"Columns found: {df.columns.tolist()}"
        )

    # Select only individual biological replicate columns for the two groups.
    # Avoid Dex_FPKM and Untreated_FPKM, which are condition-level summaries.
    untreated_cols = [c for c in df.columns if c.startswith("Untreated_LL")]
    dex_cols = [c for c in df.columns if c.startswith("Dex_LL")]

    if len(untreated_cols) < 2 or len(dex_cols) < 2:
        raise ValueError(
            "Could not find at least two replicate columns for each group.\n"
            f"Untreated columns found: {untreated_cols}\n"
            f"Dex columns found: {dex_cols}\n"
            f"All source columns: {df.columns.tolist()}"
        )

    sample_cols = untreated_cols + dex_cols
    expression = df[["gene_id"] + sample_cols].copy()
    expression["gene_id"] = expression["gene_id"].astype(str).str.strip()

    for col in sample_cols:
        expression[col] = pd.to_numeric(expression[col], errors="coerce")

    expression = expression.dropna(subset=["gene_id"] + sample_cols)
    expression = expression[expression["gene_id"] != ""]
    expression = expression.drop_duplicates(subset="gene_id", keep="first")

    metadata_rows = []
    for col in untreated_cols:
        metadata_rows.append({"sample_id": col, "group": "Control"})
    for col in dex_cols:
        metadata_rows.append({"sample_id": col, "group": "Treatment"})
    metadata = pd.DataFrame(metadata_rows, columns=["sample_id", "group"])

    # Save outputs in exactly the formats expected by the existing analysis.py.
    expression.to_csv(EXPRESSION_OUT, index=False)
    metadata.to_csv(METADATA_OUT, index=False)

    print("\nPreparation complete.")
    print(f"Genes: {len(expression):,}")
    print(f"Control samples (untreated): {len(untreated_cols)}")
    print(f"Treatment samples (Dex): {len(dex_cols)}")
    print(f"Expression matrix: {EXPRESSION_OUT}")
    print(f"Sample metadata:   {METADATA_OUT}")
    print("\nMetadata:")
    print(metadata.to_string(index=False))
    print("\nExpression preview:")
    print(expression.head(3).to_string(index=False))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise
