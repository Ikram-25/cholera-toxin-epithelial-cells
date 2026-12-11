# Cellular Effects of Cholera Toxin on Intestinal Epithelial Cells - Master 1 SNV

## Objective
Learn to publish, document, and update a scientific project on GitHub while investigating molecular and transcriptomic responses of intestinal epithelial cells to *Vibrio cholerae* cholera toxin using reproducible Python tools.

## Data
The project combines public biological reference records (human *CFTR* transcript `NM_000492.4` from NCBI, cholera toxin subunit A `P01555` from UniProt, and structure `1XTC` from RCSB PDB) with a simulated gene expression dataset (`data/epithelial_expression.csv`) modeling control vs. cholera toxin exposure.

## Organisation
- `data/` : reference biological files (`FASTA`, `JSON`, `PDB`) and gene expression matrix (`CSV`)
- `scripts/` : automated Python analysis and visualization script (`run_project.py`)
- `results/` : differential expression statistics (`deg_results.csv`)
- `figures/` : generated plots (`volcano_plot.png`, `heatmap_top20.png`, `expression_distribution.png`)
- `docs/` : practical-session report (`report.md`)

## Authors
Speciality: Pharmacotoxicology.

## Note
The gene expression dataset is simulated and intended for teaching and workflow demonstration purposes only; reference sequence, protein, and structure files come from public biological databases.
