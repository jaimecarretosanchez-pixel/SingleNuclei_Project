# Análisis Transcriptómico de Núcleo Único (snRNA-seq) en Miocardiopatía Arritmogénica (ACM)

Repositorio reproducible del análisis completo de secuenciación de ARN de núcleo único (*single-nucleus RNA sequencing*, snRNA-seq) sobre tejido miocárdico humano en **Miocardiopatía Arritmogénica (ACM)**, comparando muestras de ventrículo derecho afectado (**ACM RV**) y ventrículo izquierdo (**ACM LV**) frente a donantes sanos (**Control**).

---

## 1. Descripción General del Proyecto

El atlas final integrado cuenta con **33.018 núcleos** anotados en **9 tipos celulares**:

| Linaje Celular (`Tipo_Celular`) | Descripción |
| :--- | :--- |
| `Cardiomyocytes` | Cardiomiocitos (10.347 núcleos en subespacio intra-linaje) |
| `Endothelial Cells` | Células endoteliales (8.498 núcleos en subespacio intra-linaje) |
| `Fibroblasts` | Fibroblastos (7.552 núcleos en subespacio intra-linaje) |
| `Mural Cells` | Células murales: pericitos y músculo liso vascular (`vSMC`) (4.331 núcleos en subespacio intra-linaje) |
| `Macrophages` | Macrófagos |
| `Adipocytes` | Adipocitos |
| `T Cells` | Linfocitos T |
| `Schwann Cells` | Células de Schwann |
| `Lymphatic Endothelial Cells` | Células endoteliales linfáticas |

### Fases Analíticas Cubiertas
1. **Control de Calidad e Integración (`scanpy` + `Scrublet` + `scVI`)**: Filtrado por conteos/mitocondrial/ribosomal, eliminación de dobletes por muestra, normalización, selección de 4.000 genes altamente variables (HVGs), corrección de lote con `scVI` ($n=30$ dimensiones latentes), clustering de Leiden, exclusión del artefacto citoplasmático (Clúster 10) y refinamiento estromal entre Fibroblastos y Células Murales.
2. **Composición Celular**: Proporciones de linajes por muestra y contraste estadístico no paramétrico (Mann-Whitney U bilateral).
3. **Expresión Diferencial y Enriquecimiento Funcional**:
   - **Pseudobulk (`PyDESeq2` vía `decoupler`)**: Contrastes `VD vs Control`, `VI vs Control` y `VD vs VI`.
   - **Single-Cell (`Wilcoxon rank-sum`)**: Contrastes `ACM RV vs Control`, `ACM LV vs Control` y `ACM RV vs ACM LV`.
   - **GSEA Preranked (`GSEApy`)**: Análisis sobre `MSigDB_Hallmark_2020`, `Reactome_Pathways_2024` y `KEGG_2021_Human` y gráficos de barras horizontales para Wilcoxon.
4. **Comunicación Intercelular y Señalización Intracelular**: Tensor 4D con `LIANA` + `Tensor-cell2cell` ($Rank = 18$) y estimación de actividad de rutas intracelulares (`PROGENy` con `decoupler`).
5. **Análisis de Trayectorias y Pseudotiempo Intra-Linaje (`Monocle 3`)**: Trayectorias independientes en los 4 linajes principales (`Fibroblasts`, `Cardiomyocytes`, `Endothelial_Cells`, `Mural_Cells`) con nodo raíz anclado objetivamente en `Control`, estadística agregada por paciente (`paciente_id`) y enriquecimiento funcional `GO:BP` (`clusterProfiler`).

---

## 2. Estructura del Repositorio

```text
AnalisisNuevo/
├── README.md                                          # Documentación principal del repositorio
├── .gitignore                                         # Excluye datos pesados, resultados y archivos locales
├── environment.yml                                    # Entorno Conda (acm-snrna-seq)
├── requirements.txt                                   # Dependencias Python fijadas
├── install_r_packages.R                               # Instalador reproducible de paquetes R (CRAN/Bioc/GitHub)
├── Notebooks/
│   ├── 01_snRNAseq_Atlas_DEG_CellCommunication.ipynb    # Pipeline principal Python (Fases 0–12; Figs. 1–3, 16–20, GSEA)
│   └── 02_Intralineage_Pseudotime_Monocle3.Rmd          # Trayectorias intra-linaje Monocle 3 en R (Fig. 21)
├── Data/
│   └── .gitkeep                                       # Directorio base para objetos .h5ad / .rds (excluidos en Git)
├── Resultados/
│   └── .gitkeep                                       # Directorio base para tablas, checkpoints y figuras de resultados
└── Figuras/
    └── .gitkeep                                       # Directorio base para figuras principales en Python
```

---

## 3. Datos, Objetos y Variables de Entorno

Los archivos binarios pesados están excluidos del control de versiones mediante `.gitignore` y deben estar disponibles localmente en `Data/` o regenerarse durante la ejecución. Los archivos `.gitkeep` preservan los directorios base en cualquier clon del repositorio.

### 3.1. Objetos Esperados o Generados en `Data/`
- **Objetos globales**:
  - `Data/Adata_Normalizado.h5ad`: Objeto AnnData tras QC, eliminación de dobletes (`Scrublet`), normalización y selección de HVGs.
  - `Data/Adata_SCVI.h5ad`: Objeto con el espacio latente `scVI` (30 dimensiones) y embedding UMAP inicial (también buscado como respaldo en `../01_Datos_y_Modelos/Adata_SCVI.h5ad`).
  - `Data/AdataAnotado.h5ad`: Objeto maestro anotado final (**33.018 núcleos**, 9 linajes celulares, columnas armonizadas `condicion` y `condition`).
  - `Data/AdataFull.h5ad`: Objeto anotado con la matriz génica completa, utilizado para los contrastes de expresión diferencial Pseudobulk/Wilcoxon en el Notebook 01.
- **Objetos intra-linaje (`Data/Objetos_IntraLinaje/`)**:
  - `Seurat_<linaje>_IntraLinaje.rds` para `Fibroblasts`, `Cardiomyocytes`, `Endothelial_Cells` y `Mural_Cells`, requeridos por `Notebooks/02_Intralineage_Pseudotime_Monocle3.Rmd` (o checkpoints precalculados `Resultados/Pseudotime/Checkpoints/Checkpoint_Monocle3_<linaje>.rds`).

### 3.2. Datos Crudos Externos (CellBender / CellRanger `.h5`)
- Las matrices crudas `.h5` filtradas por CellBender/CellRanger **no se incluyen en el repositorio**. Para leerlas desde almacenamiento local, define `export ACM_CELLBENDER_DIR=/ruta/a/Resultados_CellRanger`.
- Si `ACM_CELLBENDER_DIR` no está definida o la ruta no existe, `Notebooks/01_snRNAseq_Atlas_DEG_CellCommunication.ipynb` recurre automáticamente al respaldo cargando `Data/AdataAnotado.h5ad`, `Data/Adata_SCVI.h5ad` o `../01_Datos_y_Modelos/Adata_SCVI.h5ad`.

### 3.3. Variables de Entorno Opcionales
Ambos cuadernos resuelven automáticamente la raíz del proyecto (`AnalisisNuevo`) ascendiendo desde el directorio de trabajo hasta localizar `Data/` y `Resultados/`. De forma opcional pueden configurarse:

| Variable | Uso | Valor por defecto / Ejemplo |
| :--- | :--- | :--- |
| `ACM_SNRNA_ROOT` | Fuerza la ruta raíz del repositorio (`AnalisisNuevo`). | Detección automática |
| `ACM_CELLBENDER_DIR` | Directorio con los archivos `.h5` crudos de CellBender/CellRanger. | Vacío por defecto (usa respaldo `.h5ad`) |
| `ACM_ART_DIR` | Carpeta externa opcional del manuscrito para copiar `Figura21.pdf`. | `../../../Artículo_SingleCell` (relativo a la raíz) |

---

## 4. Instalación del Entorno

### 4.1. Entorno Python
**Opción A — Conda / Mamba (recomendado):**
```bash
conda env create -f environment.yml
conda activate acm-snrna-seq
```

**Opción B — `pip` sobre un entorno virtual Python (`>= 3.11`):**
```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

> **Nota sobre GPU/CUDA:** `torch>=2.1.0`, `scvi-tools>=1.1.0` y `tensorly==0.9.0` aprovechan aceleración CUDA automáticamente si hay una GPU disponible (haciendo *fallback* a CPU/NumPy en caso contrario).

### 4.2. Entorno R
En sistemas Linux (Ubuntu/Debian), asegúrate de contar con las librerías del sistema necesarias para compilar dependencias espaciales y HDF5 requeridas por `monocle3`:
```bash
sudo apt-get install -y libudunits2-dev libgdal-dev libgeos-dev libproj-dev \
  libhdf5-dev libcurl4-openssl-dev libssl-dev libxml2-dev libfontconfig1-dev
```

A continuación, ejecuta el script de instalación (instala únicamente los paquetes faltantes desde CRAN, Bioconductor y GitHub):
```bash
Rscript install_r_packages.R
```

---

## 5. Orden de Ejecución

1. **Pipeline principal en Python (`Notebooks/01_snRNAseq_Atlas_DEG_CellCommunication.ipynb`, Fases 0–12)**:
   Ejecutar secuencialmente en JupyterLab o mediante `nbconvert`:
   ```bash
   jupyter lab Notebooks/01_snRNAseq_Atlas_DEG_CellCommunication.ipynb
   ```
   - **Fases 1–8**: Ingesta (CellBender o respaldo `.h5ad`), QC, `Scrublet`, normalización (`Data/Adata_Normalizado.h5ad`), integración `scVI` (`Data/Adata_SCVI.h5ad`), clustering Leiden, exclusión Clúster 10, refinamiento estromal y exportación de `Data/AdataAnotado.h5ad`, `Figure1.pdf`, `TopMarcadoresMurales.pdf` y `Figure2.pdf`.
   - **Fase 9**: Proporciones celulares y comparación estadística $\rightarrow$ `Figure3.pdf` y tablas en `Resultados/`.
   - **Fases 10–11**: Expresión diferencial (`PyDESeq2` en `Resultados/PseudoBulk/DEGs/` y `Wilcoxon` en `Resultados/WilcoxonTest/DEGs/`) y enriquecimiento `GSEApy` (`Resultados/*/GSEA_Tablas/` + `Resultados/WilcoxonTest/GSEA_Graficos_Barras/`).
   - **Fase 12**: Comunicación intercelular con `LIANA` + `Tensor-cell2cell` ($Rank = 18$) y actividad `PROGENy` $\rightarrow$ **Figuras 16–20** en `Resultados/Comunicacion_Celular/Figuras/`.

2. **Análisis de Trayectorias Intra-Linaje con Monocle 3 (`Notebooks/02_Intralineage_Pseudotime_Monocle3.Rmd`, Figura 21)**:
   ```bash
   Rscript -e 'rmarkdown::render("Notebooks/02_Intralineage_Pseudotime_Monocle3.Rmd")'
   ```
   Procesa los 4 linajes (`Fibroblasts`, `Cardiomyocytes`, `Endothelial_Cells`, `Mural_Cells`) reutilizando `Resultados/Pseudotime/Checkpoints/Checkpoint_Monocle3_*.rds` si existen o calculándolos desde `Data/Objetos_IntraLinaje/Seurat_*_IntraLinaje.rds`, y exporta las tablas estadísticas/GO en `Resultados/Pseudotime/Tablas/` y **Figura 21** (`Figura21_IntraLinaje_Completa.{pdf,png}`) en `Resultados/Pseudotime/Figuras/`.
