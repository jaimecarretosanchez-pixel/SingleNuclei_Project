# Single-Nucleus RNA Sequencing (snRNA-seq) Analysis in Arrhythmogenic Cardiomyopathy (ACM)

Reproducible repository for the complete single-nucleus RNA sequencing (snRNA-seq) analysis of human myocardial tissue in **Arrhythmogenic Cardiomyopathy (ACM)**, comparing affected right ventricle (**ACM RV**) and left ventricle (**ACM LV**) samples against healthy donors (**Control**).

---

## 1. Project Overview

The final integrated atlas comprises **33,018 nuclei** annotated across **9 cell types**:

| Cell Lineage (`Tipo_Celular`) | Description |
| :--- | :--- |
| `Cardiomyocytes` | Cardiomyocytes (10,347 nuclei in intra-lineage subspace) |
| `Endothelial Cells` | Endothelial cells (8,498 nuclei in intra-lineage subspace) |
| `Fibroblasts` | Fibroblasts (7,552 nuclei in intra-lineage subspace) |
| `Mural Cells` | Mural cells: pericytes and vascular smooth muscle cells (`vSMC`) (4,331 nuclei in intra-lineage subspace) |
| `Macrophages` | Macrophages |
| `Adipocytes` | Adipocytes |
| `T Cells` | T lymphocytes |
| `Schwann Cells` | Schwann cells |
| `Lymphatic Endothelial Cells` | Lymphatic endothelial cells |

### Analytical Phases Covered
1. **Quality Control & Integration (`scanpy` + `Scrublet` + `scVI`)**: Count/mitochondrial/ribosomal filtering, per-sample doublet removal, normalization, selection of 4,000 highly variable genes (HVGs), batch correction with `scVI` ($n=30$ latent dimensions), Leiden clustering, exclusion of cytoplasmic artifact (Cluster 10), and stromal refinement separating Fibroblasts from Mural Cells.
2. **Cell Composition**: Lineage proportions per sample and non-parametric statistical comparison (two-sided Mann-Whitney U test).
3. **Differential Expression & Functional Enrichment**:
   - **Pseudobulk (`PyDESeq2` via `decoupler`)**: `VD_vs_Control`, `VI_vs_Control`, and `VD_vs_VI` contrasts.
   - **Single-Cell (`Wilcoxon rank-sum`)**: `ACM RV vs Control`, `ACM LV vs Control`, and `ACM RV vs ACM LV` contrasts.
   - **GSEA Preranked (`GSEApy`)**: Enrichment across `MSigDB_Hallmark_2020`, `Reactome_Pathways_2024`, and `KEGG_2021_Human`, plus horizontal bar plots for Wilcoxon results.
4. **Cell-Cell Communication & Intracellular Signaling**: 4D tensor decomposition with `LIANA` + `Tensor-cell2cell` ($Rank = 18$) and intracellular pathway activity inference (`PROGENy` via `decoupler`).
5. **Intra-Lineage Trajectory & Pseudotime Analysis (`Monocle 3`)**: Independent trajectories for the 4 major lineages (`Fibroblasts`, `Cardiomyocytes`, `Endothelial_Cells`, `Mural_Cells`) with root node objectively anchored in `Control` cells, patient-level aggregated statistics (`paciente_id`), and `GO:BP` functional enrichment (`clusterProfiler`).

---

## 2. Repository Structure

```text
AnalisisNuevo/
├── README.md                                          # Main repository documentation
├── .gitignore                                         # Excludes heavy data, outputs, and local-only files
├── environment.yml                                    # Conda environment (acm-snrna-seq)
├── requirements.txt                                   # Pinned Python dependencies
├── install_r_packages.R                               # Reproducible R package installer (CRAN/Bioc/GitHub)
├── Notebooks/
│   ├── 01_snRNAseq_Atlas_DEG_CellCommunication.ipynb  # Main Python pipeline (Phases 0–12; Figs. 1–3, 16–20, GSEA)
│   └── 02_Intralineage_Pseudotime_Monocle3.Rmd        # R Monocle 3 intra-lineage trajectories (Fig. 21)
├── Data/
│   └── .gitkeep                                       # Placeholder for .h5ad / .rds objects (excluded from Git)
├── Resultados/
│   └── .gitkeep                                       # Placeholder for tables, checkpoints, and result figures
└── Figuras/
    └── .gitkeep                                       # Placeholder for main Python figures
```

---

## 3. Data, Objects, and Environment Variables

Heavy binary files are excluded from version control via `.gitignore` and must be available locally in `Data/` or regenerated during execution. The `.gitkeep` files preserve the base directories on any fresh clone.

### 3.1. Expected or Generated Objects in `Data/`
- **Global objects**:
  - `Data/Adata_Normalizado.h5ad`: AnnData object after QC, doublet removal (`Scrublet`), normalization, and HVG selection.
  - `Data/Adata_SCVI.h5ad`: AnnData object with the `scVI` latent space (30 dimensions) and initial UMAP embedding (also searched as fallback in `../01_Datos_y_Modelos/Adata_SCVI.h5ad`).
  - `Data/AdataAnotado.h5ad`: Final master annotated object (**33,018 nuclei**, 9 cell lineages, harmonized `condicion` and `condition` columns).
  - `Data/AdataFull.h5ad`: Annotated object with the full gene matrix, used for Pseudobulk/Wilcoxon differential expression contrasts in Notebook 01.
- **Intra-lineage objects (`Data/Objetos_IntraLinaje/`)**:
  - `Seurat_<lineage>_IntraLinaje.rds` for `Fibroblasts`, `Cardiomyocytes`, `Endothelial_Cells`, and `Mural_Cells`, required by `Notebooks/02_Intralineage_Pseudotime_Monocle3.Rmd` (or precomputed checkpoints `Resultados/Pseudotime/Checkpoints/Checkpoint_Monocle3_<lineage>.rds`).

### 3.2. External Raw Data (CellBender / CellRanger `.h5`)
- Raw CellBender/CellRanger-filtered `.h5` count matrices **are not included in the repository**. To read them from local storage, set `export ACM_CELLBENDER_DIR=/path/to/Resultados_CellRanger`.
- If `ACM_CELLBENDER_DIR` is unset or the path does not exist, `Notebooks/01_snRNAseq_Atlas_DEG_CellCommunication.ipynb` automatically falls back to loading `Data/AdataAnotado.h5ad`, `Data/Adata_SCVI.h5ad`, or `../01_Datos_y_Modelos/Adata_SCVI.h5ad`.

### 3.3. Optional Environment Variables
Both notebooks automatically resolve the project root (`AnalisisNuevo`) by walking up parent directories until `Data/` and `Resultados/` are found. Optionally, you can configure:

| Variable | Purpose | Default / Example |
| :--- | :--- | :--- |
| `ACM_SNRNA_ROOT` | Overrides the repository root path (`AnalisisNuevo`). | Auto-detected |
| `ACM_CELLBENDER_DIR` | Directory containing raw CellBender/CellRanger `.h5` files. | Empty by default (falls back to `.h5ad`) |
| `ACM_ART_DIR` | Optional external manuscript folder where `Figura21.pdf` is copied. | `../../../Artículo_SingleCell` (relative to root) |

---

## 4. Environment Setup

### 4.1. Python Environment
**Option A — Conda / Mamba (recommended):**
```bash
conda env create -f environment.yml
conda activate acm-snrna-seq
```

**Option B — `pip` inside a Python virtual environment (`>= 3.11`):**
```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

> **Note on GPU/CUDA:** `torch>=2.1.0`, `scvi-tools>=1.1.0`, and `tensorly==0.9.0` automatically leverage CUDA acceleration when a GPU is available (falling back to CPU/NumPy otherwise).

### 4.2. R Environment
On Linux (Ubuntu/Debian), ensure the required system libraries for compiling spatial and HDF5 dependencies (`monocle3`) are installed:
```bash
sudo apt-get install -y libudunits2-dev libgdal-dev libgeos-dev libproj-dev \
  libhdf5-dev libcurl4-openssl-dev libssl-dev libxml2-dev libfontconfig1-dev
```

Then run the installer script (installs only missing packages from CRAN, Bioconductor, and GitHub):
```bash
Rscript install_r_packages.R
```

---

## 5. Execution Order

1. **Main Python Pipeline (`Notebooks/01_snRNAseq_Atlas_DEG_CellCommunication.ipynb`, Phases 0–12)**:
   Run sequentially in JupyterLab or via `nbconvert`:
   ```bash
   jupyter lab Notebooks/01_snRNAseq_Atlas_DEG_CellCommunication.ipynb
   ```
   - **Phases 1–8**: Data ingestion (CellBender or `.h5ad` fallback), QC, `Scrublet`, normalization (`Data/Adata_Normalizado.h5ad`), `scVI` integration (`Data/Adata_SCVI.h5ad`), Leiden clustering, Cluster 10 exclusion, stromal refinement, and export of `Data/AdataAnotado.h5ad`, `Figure1.pdf`, `TopMarcadoresMurales.pdf`, and `Figure2.pdf`.
   - **Phase 9**: Cell proportions and statistical comparisons $\rightarrow$ `Figure3.pdf` and summary tables in `Resultados/`.
   - **Phases 10–11**: Differential expression (`PyDESeq2` in `Resultados/PseudoBulk/DEGs/` and `Wilcoxon` in `Resultados/WilcoxonTest/DEGs/`) and `GSEApy` enrichment (`Resultados/*/GSEA_Tablas/` + `Resultados/WilcoxonTest/GSEA_Graficos_Barras/`).
   - **Phase 12**: Cell-cell communication with `LIANA` + `Tensor-cell2cell` ($Rank = 18$) and `PROGENy` pathway activity $\rightarrow$ **Figures 16–20** in `Resultados/Comunicacion_Celular/Figuras/`.

2. **Intra-Lineage Trajectory Analysis with Monocle 3 (`Notebooks/02_Intralineage_Pseudotime_Monocle3.Rmd`, Figure 21)**:
   ```bash
   Rscript -e 'rmarkdown::render("Notebooks/02_Intralineage_Pseudotime_Monocle3.Rmd")'
   ```
   Processes all 4 lineages (`Fibroblasts`, `Cardiomyocytes`, `Endothelial_Cells`, `Mural_Cells`), reusing `Resultados/Pseudotime/Checkpoints/Checkpoint_Monocle3_*.rds` if present or computing them from `Data/Objetos_IntraLinaje/Seurat_*_IntraLinaje.rds`, and exports statistical/GO tables to `Resultados/Pseudotime/Tablas/` and **Figure 21** (`Figura21_IntraLinaje_Completa.{pdf,png}`) to `Resultados/Pseudotime/Figuras/`.
