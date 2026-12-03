#!/usr/bin/env Rscript
# ==============================================================================
# Instalación reproducible de dependencias en R para el pipeline snRNA-seq (ACM)
# Instala únicamente los paquetes requeridos por Notebooks/02_Intralineage_Pseudotime_Monocle3.Rmd
# que no se encuentren ya instalados.
#
# Nota para Linux (Ubuntu/Debian): paquetes como monocle3, sf y terra
# requieren librerías del sistema antes de compilar desde fuente:
#   sudo apt-get install -y libudunits2-dev libgdal-dev libgeos-dev libproj-dev \
#     libhdf5-dev libcurl4-openssl-dev libssl-dev libxml2-dev libfontconfig1-dev
# ==============================================================================

repos_cfg <- getOption("repos")
cran_repo <- if (!is.null(repos_cfg) && "CRAN" %in% names(repos_cfg)) unname(repos_cfg["CRAN"]) else NA_character_
if (is.na(cran_repo) || !nzchar(cran_repo) || identical(cran_repo, "@CRAN@")) {
  options(repos = c(CRAN = "https://cloud.r-project.org"))
}

installed_pkgs <- rownames(installed.packages())

install_cran_if_missing <- function(pkgs) {
  missing <- pkgs[!(pkgs %in% installed_pkgs)]
  if (length(missing) == 0) {
    message("[CRAN] Todos los paquetes ya están instalados.")
    return(invisible(NULL))
  }
  message("[CRAN] Instalando paquetes faltantes: ", paste(missing, collapse = ", "))
  install.packages(missing, dependencies = TRUE)
  installed_pkgs <<- rownames(installed.packages())
}

install_bioc_if_missing <- function(pkgs) {
  missing <- pkgs[!(pkgs %in% installed_pkgs)]
  if (length(missing) == 0) {
    message("[Bioconductor] Todos los paquetes ya están instalados.")
    return(invisible(NULL))
  }
  message("[Bioconductor] Instalando paquetes faltantes: ", paste(missing, collapse = ", "))
  BiocManager::install(missing, update = FALSE, ask = FALSE)
  installed_pkgs <<- rownames(installed.packages())
}

install_github_if_missing <- function(pkg_repo_map) {
  for (pkg in names(pkg_repo_map)) {
    if (pkg %in% installed_pkgs) {
      message("[GitHub] Ya instalado: ", pkg)
    } else {
      repo <- pkg_repo_map[[pkg]]
      message("[GitHub] Instalando ", pkg, " desde ", repo, " ...")
      remotes::install_github(repo, upgrade = "never", dependencies = TRUE)
      installed_pkgs <<- rownames(installed.packages())
    }
  }
}

cran_packages <- c(
  "tidyverse",
  "Seurat",
  "Matrix",
  "igraph",
  "patchwork",
  "viridis",
  "RColorBrewer",
  "rmarkdown",
  "knitr",
  "here",
  "remotes",
  "BiocManager"
)

bioc_packages <- c(
  "clusterProfiler",
  "org.Hs.eg.db",
  "enrichplot",
  "SingleCellExperiment"
)

github_packages <- list(
  monocle3       = "cole-trapnell-lab/monocle3",
  SeuratWrappers = "satijalab/seurat-wrappers"
)

install_cran_if_missing(cran_packages)
install_bioc_if_missing(bioc_packages)
install_github_if_missing(github_packages)

# Verificación final de disponibilidad
all_required <- c(cran_packages, bioc_packages, names(github_packages))
failed <- all_required[!vapply(all_required, requireNamespace, logical(1), quietly = TRUE)]

if (length(failed) > 0) {
  warning("No se pudieron cargar los siguientes paquetes tras la instalación: ",
          paste(failed, collapse = ", "))
} else {
  message("\n[OK] Todas las dependencias de R (", length(all_required),
          " paquetes) están instaladas y disponibles.")
}
