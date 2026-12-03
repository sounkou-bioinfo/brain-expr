# Allen Developing Mouse Brain Atlas (in situ hybridisation), read live through the
# public RMA API. The CSV output is parsed with utils::read.csv, which works in webR.

ALLEN_API <- "https://api.brain-map.org/api/v2/data/query.csv"
ALLEN_AGES <- c("E11.5", "E13.5", "E15.5", "E18.5", "P4", "P14", "P28", "P56")
# Structures of the developmental ontology (graph 17), valid at every age including P56.
# This ontology has no separate MGE and LGE: SPall is the whole subpallium.
ALLEN_REGIONS <- c(SPall = "Sous-pallium (dont MGE et LGE)",
                   CSPall = "Striatum et noyaux de la base",
                   ASPall = "Amygdale sous-palliale",
                   Pall = "Pallium",
                   DPall = "Cortex (pallium dorsal)",
                   MPall = "Hippocampe (pallium médian)")
ALLEN_MAX_GENES <- 30L

# One RMA query; returns a data.frame, or NULL when the API reports no match.
# A network failure is an error.
allen_csv <- function(criteria, tabular, include = NULL) {
  q <- c(criteria = criteria, include = include, tabular = tabular, num_rows = "5000")
  url <- paste0(ALLEN_API, "?",
                paste(names(q), vapply(q, utils::URLencode, "", reserved = TRUE), sep = "=", collapse = "&"))
  f <- tempfile(fileext = ".csv"); on.exit(unlink(f))
  old <- options(timeout = 60); on.exit(options(old), add = TRUE)
  utils::download.file(url, f, quiet = TRUE, mode = "wb")
  txt <- readLines(f, warn = FALSE, encoding = "UTF-8")
  # A query without any match is answered with a "Data Access error" message.
  if (length(txt) == 0 || !grepl("^[A-Za-z_]+,", txt[1])) return(NULL)
  utils::read.csv(text = txt, stringsAsFactors = FALSE)
}

# Experiments and per-structure expression of one gene.
allen_one <- function(g, fetch = allen_csv) {
  ex <- fetch(sprintf(paste0("model::SectionDataSet,rma::criteria,[failed$eqfalse],",
                             "products[abbreviation$eq'DevMouse'],genes[acronym$il'%s']"), gsub("'", "", g, fixed = TRUE)),
              "data_sets.id,genes.acronym as gene,ages.name as age",
              include = "specimen(donor(age)),genes")
  empty <- list(exp = data.frame(id = integer(), gene = character(), age = character()),
                vals = data.frame(id = integer(), region = character(), energy = numeric(),
                                  density = numeric()))
  if (is.null(ex)) return(empty)
  ex <- ex[ex$age %in% ALLEN_AGES, , drop = FALSE]
  if (nrow(ex) == 0) return(empty)
  v <- fetch(sprintf(paste0("model::StructureUnionize,rma::criteria,[section_data_set_id$in%s],",
                            "structure[graph_id$eq17],structure[acronym$in%s]"),
                     paste(ex$id, collapse = ","),
                     paste0("'", names(ALLEN_REGIONS), "'", collapse = ",")),
             paste0("structure_unionizes.section_data_set_id as id,structures.acronym as region,",
                    "structure_unionizes.expression_energy as energy,",
                    "structure_unionizes.expression_density as density"),
             include = "structure")
  list(exp = ex, vals = if (is.null(v)) empty$vals else v)
}

# In situ data for a vector of mouse symbols (first ALLEN_MAX_GENES used). Results are cached
# per gene in `cache`, an environment. Returns
#   tiles: gene x age x region, mean expression energy over the gene's experiments;
#   experiments: one row per experiment, with its Allen viewer URL;
#   none: genes without any experiment.
allen_ish <- function(genes, cache = new.env(), fetch = allen_csv) {
  genes <- head(unique(genes[nzchar(genes)]), ALLEN_MAX_GENES)
  for (g in genes) {
    key <- tolower(g)
    if (is.null(cache[[key]])) cache[[key]] <- allen_one(g, fetch)
  }
  res <- lapply(genes, function(g) {
    r <- cache[[tolower(g)]]
    list(exp = if (nrow(r$exp)) cbind(r$exp[c("id", "age")], gene = g) else NULL,
         vals = if (nrow(r$vals)) merge(r$vals, cbind(r$exp[c("id", "age")], gene = g), by = "id") else NULL)
  })
  exps <- do.call(rbind, lapply(res, `[[`, "exp"))
  vals <- do.call(rbind, lapply(res, `[[`, "vals"))
  none <- setdiff(genes, if (is.null(exps)) character() else exps$gene)
  if (is.null(exps)) return(list(tiles = NULL, experiments = NULL, none = none))
  tiles <- stats::aggregate(energy ~ gene + age + region, vals, mean)
  tiles$gene <- factor(tiles$gene, levels = rev(genes))
  tiles$age <- factor(tiles$age, levels = ALLEN_AGES)
  tiles$region <- factor(ALLEN_REGIONS[tiles$region], levels = ALLEN_REGIONS)
  exps$age <- factor(exps$age, levels = ALLEN_AGES)
  exps$url <- sprintf("https://developingmouse.brain-map.org/experiment/show/%d", exps$id)
  exps <- exps[order(match(exps$gene, genes), exps$age), c("gene", "age", "id", "url")]
  list(tiles = tiles, experiments = exps, none = none)
}
