# Project Report: Cellular Effects of Cholera Toxin on Intestinal Epithelial Cells

## 1. Biological Context
Cholera toxin produced by *Vibrio cholerae* binds intestinal epithelial cell surfaces, elevates intracellular cyclic AMP (cAMP) signaling, and promotes chloride and water secretion (involving channels such as CFTR), leading to severe watery diarrhea.

## 2. Data Sources and Reproducibility
- **Public Reference Data**: Human `CFTR` transcript (`NM_000492.4` via NCBI Entrez/Biopython), Cholera enterotoxin subunit A entry (`P01555` via UniProt REST API), and structure `1XTC` (via RCSB PDB).
- **Simulated Educational Data**: The gene expression table (`data/epithelial_expression.csv`) is synthetically generated in Python to demonstrate differential expression workflow, multiple-testing correction, and visualization.

## 3. Interoperability and Open Formats
Standard open formats (`FASTA`, `JSON`, `PDB`, `CSV`, `PNG`, `MD`) allow seamless exchange of biological data and reproducible inspection across tools and collaborators on GitHub.
