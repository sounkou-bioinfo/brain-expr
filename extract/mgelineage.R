#!/usr/bin/env Rscript
# Builds the "mi2018" and "keefe2023" stores: full-length (Smart-seq / C1) atlases
# of the medial ganglionic eminence (MGE) lineage.
#
#   mi2018    mouse CD1, Fluidigm C1, dMGE / vMGE / CGE at E12.5 and E14.5
#             (Mi et al. 2018, GSE109796)
#   keefe2023 human MGE, 10-15 pcw, plate-based (Keefe et al. 2023, GSE230467)
#
# Counts are reads, not UMI. Both stores use the int32 count format (format 2).
#
# Usage: Rscript extract/mgelineage.R <raw_dir> <out_dir>
#   <raw_dir> is filled by extract/fetch_mgelineage.sh; the stores are written to
#   <out_dir>/mi2018 and <out_dir>/keefe2023.

here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "..", "app", "store.R"))
source(file.path(here, "lib.R"))
source(file.path(here, "celltypes.R"))

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
raw <- args[1]; out <- args[2]

MIN_GENES <- 1000L

# Rounds counts to integers, drops cells with fewer than MIN_GENES detected genes.
qc_counts <- function(counts) {
  counts@x <- round(counts@x)
  counts <- Matrix::drop0(counts)
  counts[Matrix::rowSums(counts > 0) >= MIN_GENES, , drop = FALSE]
}

# Harmonised type of each cell from the marker genes of extract/celltypes.R.
cell_types <- function(counts) {
  total <- Matrix::rowSums(counts)
  markers <- unique(unlist(lapply(ALL_MARKERS, function(g) colnames(counts)[match(toupper(g), toupper(colnames(counts)))])))
  classify_cells(as.matrix(counts[, markers[!is.na(markers)], drop = FALSE]), total)
}

# ---- Mi 2018 ------------------------------------------------------------------

mi <- function() {
  d <- file.path(raw, "geo", "GSE109796")
  # Sample records: one block per cell, title like "C1-90-A10".
  x <- sub("\\r$", "", readLines(file.path(d, "samples.txt")))
  blk <- cumsum(grepl("^\\^SAMPLE", x))
  field <- function(key) {
    k <- grep(key, x, fixed = TRUE)
    sub(paste0("^.*", key), "", x[k])[match(seq_len(max(blk)), blk[k])]
  }
  samples <- data.frame(gsm = field("!Sample_geo_accession = "), title = field("!Sample_title = "),
                        tissue = field("!Sample_characteristics_ch1 = tissue: "),
                        age = field("!Sample_characteristics_ch1 = age: "))
  # The first tissue characteristic is the region; "Brain" is the source tissue.
  tis <- vapply(split(x[grep("!Sample_characteristics_ch1 = tissue: ", x)],
                      blk[grep("!Sample_characteristics_ch1 = tissue: ", x)]),
                function(v) sub("^.*tissue: ", "", v[1]), "")
  samples$tissue <- unname(tis[as.character(seq_len(max(blk)))])
  stopifnot(!anyDuplicated(samples$title), all(samples$tissue %in% c("dMGE", "vMGE", "CGE")),
            all(samples$age %in% c("E12.5", "E14.5")))

  counts <- read_dense_counts(file.path(d, "GSE109796_Oscar.GEO.singleCell.gene.count.txt.gz"), "\t",
                              symbol = function(id) sub("^[^|]*\\|", "", id))
  # Matrix column "C1-90_A10_<barcode>_..." is sample title "C1-90-A10" (chip, well).
  title <- sub("^(C1-[0-9]+(-[0-9]+)?)[-_]([A-H][0-9]+)_.*$", "\\1-\\3", rownames(counts))
  m <- match(title, samples$title)
  stopifnot(!anyNA(m), !anyDuplicated(m), nrow(samples) == nrow(counts))
  samples <- samples[m, ]
  message(sprintf("Mi 2018: %d cells matched to GEO samples", nrow(samples)))

  keep <- Matrix::rowSums(counts > 0) >= MIN_GENES
  counts <- qc_counts(counts); samples <- samples[keep, ]
  message(sprintf("Mi 2018: %d cells with >= %d genes", nrow(counts), MIN_GENES))

  region <- c(dMGE = "MGE dorsale", vMGE = "MGE ventrale", CGE = "CGE")[samples$tissue]
  cells <- data.frame(stage = samples$age, stage_rank = as.numeric(sub("E", "", samples$age)),
                      Type = cell_types(counts), Region = unname(region), gsm = samples$gsm)
  o <- order(cells$stage_rank, cells$Region)
  write_store_matrix(file.path(out, "mi2018"), cells = cells[o, ], counts = counts[o, ], meta = list(
    id = "mi2018", species = "mouse",
    label = "Souris · MGE dorsale/ventrale et CGE, E12.5 et E14.5 (Mi 2018)",
    citation = "Mi et al. 2018, Science 360:81-85. doi:10.1126/science.aar6821",
    levels = c("Type", "Region"), filter_level = "Region",
    sampling = sprintf(paste("toutes les cellules Fluidigm C1 avec au moins %d gènes détectés;",
                             "lectures séquencées en pleine longueur (Smart-seq), pas des UMI"), MIN_GENES)))
}

# ---- Keefe 2023 ---------------------------------------------------------------

# Ensembl gene id (without version) -> symbol, from the Ensembl REST API; cached.
ensembl_symbols <- function(ids, cache) {
  if (file.exists(cache)) {
    tab <- read.delim(cache, stringsAsFactors = FALSE, quote = "")
  } else {
    tab <- do.call(rbind, lapply(split(ids, ceiling(seq_along(ids) / 1000)), function(b) {
      res <- httr::POST("https://rest.ensembl.org/lookup/id", httr::accept_json(),
                        httr::content_type_json(), httr::timeout(300),
                        body = jsonlite::toJSON(list(ids = as.list(b)), auto_unbox = TRUE))
      httr::stop_for_status(res)
      r <- httr::content(res, as = "parsed")
      data.frame(id = names(r), symbol = vapply(r, function(e) if (is.null(e$display_name)) NA_character_ else e$display_name, ""))
    }))
    write.table(tab, cache, sep = "\t", quote = FALSE, row.names = FALSE)
  }
  tab$symbol[match(ids, tab$id)]
}

keefe <- function() {
  d <- file.path(raw, "geo", "GSE230467")
  meta <- data.table::fread(cmd = paste("zcat", shQuote(file.path(d, "GSE230467_MGE_metadata_filtered.txt.gz"))),
                            data.table = FALSE)
  stopifnot(!anyDuplicated(meta$ID))

  f <- file.path(d, "GSE230467_MGE_counts_gene_level.txt.gz")
  ids <- sub("\\.[0-9]+$", "", scan(pipe(paste("zcat", shQuote(f), "| cut -f1 | sed 1d")),
                                    what = "", quiet = TRUE))
  stopifnot(all(grepl("^ENSG[0-9]+$", ids)))
  sym <- ensembl_symbols(ids, file.path(d, "ensembl_symbols.tsv"))
  names(sym) <- ids
  message(sprintf("Keefe 2023: %d of %d Ensembl ids have a symbol", sum(!is.na(sym)), length(sym)))
  counts <- read_dense_counts(f, "\t", symbol = function(id) sym[sub("\\.[0-9]+$", "", id)])
  stopifnot(all(meta$ID %in% rownames(counts)))
  counts <- counts[meta$ID, , drop = FALSE]

  keep <- Matrix::rowSums(round(counts) > 0) >= MIN_GENES
  counts <- qc_counts(counts); meta <- meta[keep, ]
  message(sprintf("Keefe 2023: %d cells with >= %d genes", nrow(counts), MIN_GENES))

  pcw <- as.numeric(meta$PCW)
  cells <- data.frame(stage = sprintf("%d pcw", as.integer(pcw)), stage_rank = pcw,
                      Cluster = paste("Cluster", meta$seurat_clusters),
                      Type = cell_types(counts), Sample = meta$group)
  o <- order(cells$stage_rank, cells$Cluster)
  write_store_matrix(file.path(out, "keefe2023"), cells = cells[o, ], counts = counts[o, ], meta = list(
    id = "keefe2023", species = "human",
    label = "Humain · MGE 10–15 semaines (Keefe 2023)",
    citation = "Keefe et al. 2023, Int J Mol Sci 24:8122. doi:10.3390/ijms24098122",
    levels = c("Type", "Cluster"),
    sampling = sprintf(paste("cellules MGE du jeu de métadonnées filtré de l'étude, au moins %d gènes",
                             "détectés; lectures pleine longueur (plaques), pas des UMI; comptes arrondis"),
                       MIN_GENES)))
}

dir.create(out, recursive = TRUE, showWarnings = FALSE)
mi()
keefe()
