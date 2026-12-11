import json
import os
from importlib.metadata import version
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
import seaborn as sns
from Bio import Entrez, SeqIO
from Bio.SeqUtils import gc_fraction
from scipy import stats
from statsmodels.stats.multitest import multipletests


def setup_project_directory(base_dir: Path) -> None:
    """Create main project folder and standard subdirectories."""
    base_dir.mkdir(parents=True, exist_ok=True)
    for folder in ["data", "scripts", "results", "figures", "docs"]:
        (base_dir / folder).mkdir(exist_ok=True)
    os.chdir(base_dir)
    print("Project directory ready:", Path.cwd())


def fetch_biological_references(email: str) -> None:
    """Download reference FASTA, UniProt JSON, and PDB structure files."""
    Entrez.email = email

    with Entrez.efetch(
        db="nucleotide",
        id="NM_000492.4",
        rettype="fasta",
        retmode="text",
    ) as handle:
        cftr_record = SeqIO.read(handle, "fasta")
    SeqIO.write(cftr_record, "data/human_CFTR.fasta", "fasta")
    gc_pct = gc_fraction(cftr_record.seq) * 100
    print(f"Saved data/human_CFTR.fasta | Length: {len(cftr_record.seq)} | GC%: {gc_pct:.2f}")

    uniprot_resp = requests.get("https://rest.uniprot.org/uniprotkb/P01555.json", timeout=60)
    uniprot_resp.raise_for_status()
    with open("data/cholera_toxin_subunitA.json", "w", encoding="utf-8") as f:
        json.dump(uniprot_resp.json(), f, indent=4)
    print("Saved data/cholera_toxin_subunitA.json")

    pdb_resp = requests.get("https://files.rcsb.org/download/1XTC.pdb", timeout=60)
    pdb_resp.raise_for_status()
    Path("data/cholera_toxin_1XTC.pdb").write_bytes(pdb_resp.content)
    print("Saved data/cholera_toxin_1XTC.pdb")


def run_expression_analysis() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Create intestinal epithelial expression table and run differential statistics."""
    rng = np.random.default_rng(42)
    genes = [f"IEC_Gene_{i}" for i in range(1, 151)]
    ctrl_cols = ["Control_1", "Control_2", "Control_3", "Control_4"]
    tox_cols = ["CholeraToxin_1", "CholeraToxin_2", "CholeraToxin_3", "CholeraToxin_4"]

    matrix = rng.normal(loc=7.5, scale=0.3, size=(150, 8))
    matrix[:10, 4:] += 1.9
    matrix[10:20, 4:] -= 1.7

    expr_df = pd.DataFrame(matrix, index=genes, columns=ctrl_cols + tox_cols)
    expr_df.index.name = "Gene_ID"
    expr_df.to_csv("data/epithelial_expression.csv")

    log2_fc = expr_df[tox_cols].mean(axis=1) - expr_df[ctrl_cols].mean(axis=1)
    _, p_vals = stats.ttest_ind(expr_df[tox_cols], expr_df[ctrl_cols], axis=1, equal_var=False)
    p_vals = np.nan_to_num(p_vals, nan=1.0)
    _, adj_p, _, _ = multipletests(p_vals, alpha=0.05, method="fdr_bh")

    deg_df = pd.DataFrame(
        {
            "mean_control": expr_df[ctrl_cols].mean(axis=1),
            "mean_toxin": expr_df[tox_cols].mean(axis=1),
            "log2FC": log2_fc,
            "p_value": p_vals,
            "adj_p_value": adj_p,
        },
        index=genes,
    )
    deg_df.index.name = "Gene_ID"
    deg_df.sort_values("adj_p_value", inplace=True)
    deg_df.to_csv("results/deg_results.csv")
    print("Saved data/epithelial_expression.csv and results/deg_results.csv")
    return expr_df, deg_df


def generate_figures(expr_df: pd.DataFrame, deg_df: pd.DataFrame) -> None:
    """Create and save volcano plot, heatmap, and sample expression distribution."""
    x = deg_df["log2FC"]
    y = -np.log10(deg_df["adj_p_value"].clip(lower=1e-300))
    colors = np.where(
        (x >= 1.0) & (deg_df["adj_p_value"] < 0.05),
        "crimson",
        np.where((x <= -1.0) & (deg_df["adj_p_value"] < 0.05), "royalblue", "lightgray"),
    )

    plt.figure(figsize=(8.5, 5.5))
    plt.scatter(x, y, c=colors, alpha=0.85, s=26)
    plt.axvline(1.0, linestyle="--", color="black", linewidth=0.9)
    plt.axvline(-1.0, linestyle="--", color="black", linewidth=0.9)
    plt.axhline(-np.log10(0.05), linestyle="--", color="black", linewidth=0.9)
    plt.xlabel("Log2 Fold Change (Cholera Toxin vs. Control)")
    plt.ylabel("-log10(Adjusted p-value)")
    plt.title("Intestinal Epithelial Cells Response to Cholera Toxin")
    plt.tight_layout()
    plt.savefig("figures/volcano_plot.png", dpi=200)
    plt.close()

    top20 = expr_df.var(axis=1).nlargest(20).index
    grid = sns.clustermap(expr_df.loc[top20], z_score=0, cmap="RdBu_r", figsize=(9, 7))
    grid.savefig("figures/heatmap_top20.png", dpi=200)
    plt.close()

    plt.figure(figsize=(8, 4.8))
    plt.hist(expr_df.iloc[:, 0], bins=25, edgecolor="black", alpha=0.8)
    plt.xlabel("Log2 Expression Value")
    plt.ylabel("Frequency")
    plt.title(f"Expression Distribution ({expr_df.columns[0]})")
    plt.tight_layout()
    plt.savefig("figures/expression_distribution.png", dpi=200)
    plt.close()
    print("Saved figures in figures/")


def write_project_metadata_files() -> None:
    """Create requirements.txt, .gitignore, README.md, and docs/report.md."""
    pkgs = [
        "numpy",
        "pandas",
        "scipy",
        "matplotlib",
        "seaborn",
        "biopython",
        "requests",
        "GEOparse",
        "statsmodels",
    ]
    with open("requirements.txt", "w", encoding="utf-8") as f:
        for pkg in pkgs:
            f.write(f"{pkg}=={version(pkg)}\n")

    gitignore_content = """__pycache__/
*.pyc
.ipynb_checkpoints/
*.part
*.key
.env
"""
    Path(".gitignore").write_text(gitignore_content, encoding="utf-8")

    readme_content = """# Cellular Effects of Cholera Toxin on Intestinal Epithelial Cells

## Objective
Investigate molecular and transcriptomic features associated with cholera toxin exposure in intestinal epithelial cells using reproducible open-source Python tools.

## Project Structure
- `data/`: Reference biological files (`FASTA`, `JSON`, `PDB`) and expression matrix (`CSV`).
- `scripts/run_project.py`: Automated end-to-end analysis and visualization script.
- `results/deg_results.csv`: Differential expression statistics (`log2FC`, `p_value`, `adj_p_value`).
- `figures/`: Volcano plot, clustered heatmap, and expression distribution (`PNG`).
- `docs/report.md`: Summary report distinguishing public reference data from simulated data.

## Execution
"""
    Path("README.md").write_text(readme_content, encoding="utf-8")

    report_content = """# Project Report: Cellular Effects of Cholera Toxin on Intestinal Epithelial Cells

## 1. Biological Context
Cholera toxin produced by *Vibrio cholerae* binds intestinal epithelial cell surfaces, elevates intracellular cyclic AMP (cAMP) signaling, and promotes chloride and water secretion (involving channels such as CFTR), leading to severe watery diarrhea.

## 2. Data Sources and Reproducibility
- **Public Reference Data**: Human `CFTR` transcript (`NM_000492.4` via NCBI Entrez/Biopython), Cholera enterotoxin subunit A entry (`P01555` via UniProt REST API), and structure `1XTC` (via RCSB PDB).
- **Simulated Educational Data**: The gene expression table (`data/epithelial_expression.csv`) is synthetically generated in Python to demonstrate differential expression workflow, multiple-testing correction, and visualization.

## 3. Interoperability and Open Formats
Standard open formats (`FASTA`, `JSON`, `PDB`, `CSV`, `PNG`, `MD`) allow seamless exchange of biological data and reproducible inspection across tools and collaborators on GitHub.
"""
    Path("docs/report.md").write_text(report_content, encoding="utf-8")
    print("Generated requirements.txt, .gitignore, README.md, and docs/report.md")


def main() -> None:
    project_root = Path.home() / "Desktop" / "cholera_toxin_project"
    user_email = "ikrama2k5@gmail.com"  # Replace with your real email address

    setup_project_directory(project_root)
    fetch_biological_references(user_email)
    expr_df, deg_df = run_expression_analysis()
    generate_figures(expr_df, deg_df)
    write_project_metadata_files()
    print("All project steps completed successfully!")


if __name__ == "__main__":
    main()