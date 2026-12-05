# Runs the app's server logic on every atlas and renders every output, without a browser.
# Usage: BRAIN_EXPR_DATA=<stores_dir> Rscript tests/test_app.R app
suppressPackageStartupMessages(library(shiny))
app_dir <- commandArgs(TRUE)[1]
G <- new.env()
old <- setwd(app_dir); sys.source("app.R", G); setwd(old)

genes <- paste(G$EXAMPLES$rho_core, G$EXAMPLES$lineage, "NotAGene")
for (atlas in G$ATLASES) {
  testServer(G$server, {
    session$setInputs(atlas = atlas, genes_txt = genes, pos_gene = "", go = 1)
    s <- st()
    for (lv in s$meta$levels) for (pool in c(FALSE, TRUE)) {
      session$setInputs(level = lv, stages = unique(s$cells$stage), pool = pool, minpct = 5,
                        ctfilter = "", colour = "mean_lognorm", time_metric = "pct_expressing")
      stopifnot(nrow(summ()) > 0, "NotAGene" %in% hits()$missing, !"Trio" %in% hits()$missing)
      session$setInputs(time_gene = names(blocks())[1])
      invisible(output$dot); invisible(output$dot_ui); invisible(output$tab)
      invisible(output$heat); invisible(output$heat_ui)
      if (nlevels(summ()$stage) > 1) invisible(output$time)
      session$setInputs(cx_stage = cx()$stage[1])
      session$setInputs(cx_ct = cx()$celltype[cx()$stage == input$cx_stage][1])
      invisible(output$coex); invisible(output$coex_tab)
      cat(sprintf("OK %-14s %-10s pool=%-5s stages=%d groups=%d genes=%d\n", atlas, lv, pool,
                  nlevels(summ()$stage), nlevels(summ()$celltype), length(blocks())))
    }

    # Preset lists: the full Rho regulator list loads, the heatmap groups it by family.
    rho <- G$preset_genes("rho:all", s$meta$species)
    stopifnot(length(rho) == nrow(G$RHO))
    session$setInputs(genes_txt = paste(rho, collapse = " "), go = 2, level = s$meta$levels[1], pool = FALSE)
    stopifnot(length(blocks_all()) > 140, length(blocks()) == G$MAX_DOT,
              nlevels(heat()$family) >= 5)
    invisible(output$heat)
    cat(sprintf("OK %-14s Rho list: %d genes read, %d families in the heatmap\n", atlas,
                length(blocks_all()), nlevels(heat()$family)))

    # Positive-gene filter: every kept cell expresses the gene, so it shows 100 %.
    pg <- if (s$meta$species == "human") "GAD1" else "Gad1"
    session$setInputs(genes_txt = paste(pg, "Trio"), pos_gene = pg, go = 3)
    d <- summ()
    stopifnot(all(abs(d$pct_expressing[toupper(d$gene) == toupper(pg)] - 100) < 1e-9))
    cat(sprintf("OK %-14s filter %s+: %d groups\n", atlas, pg, nlevels(d$celltype)))

    # Region filter, for atlases that declare one.
    lv <- s$meta$filter_level
    if (!is.null(lv) && !is.na(lv)) {
      r <- head(intersect(c("MGE", "MGE dorsale", "Cortex somatosensoriel", "CGE"), unique(s$cells[[lv]])), 2)
      session$setInputs(pos_gene = "", regions = r, go = 4, level = lv)
      stopifnot(all(as.character(summ()$celltype) %in% r))
      cat(sprintf("OK %-14s region filter: %s\n", atlas, paste(levels(summ()$celltype), collapse = ", ")))
    }
    invisible(output$guide)
  })
}

# Allen in situ tab: pure function against the live API (skipped offline), then the tab outputs.
offline <- inherits(try(allen_probe <- G$allen_ish(c("Rac1", "Lhx6")), silent = TRUE), "try-error")
if (offline) {
  cat("SKIP Allen ISH: API unreachable\n")
} else {
  r <- allen_probe
  stopifnot(setequal(as.character(unique(r$tiles$gene)), c("Rac1", "Lhx6")),
            all(r$tiles$age %in% G$ALLEN_AGES), nrow(r$experiments) >= 10,
            all(grepl("^https://developingmouse.brain-map.org/experiment/show/[0-9]+$", r$experiments$url)))
  r2 <- G$allen_ish(c("Rac1", "Trio"))
  stopifnot(identical(r2$none, "Trio"), nrow(r2$tiles) > 0)
  cat(sprintf("OK Allen ISH: %d experiments, %d tiles, no experiment for %s\n",
              nrow(r$experiments), nrow(r$tiles), r2$none))
  testServer(G$server, {
    session$setInputs(genes_txt = "Rac1 Lhx6 Trio", go = 1, ish_go = 1)
    stopifnot(identical(ish()$none, "Trio"))
    invisible(output$ish_plot); invisible(output$ish_ui); invisible(output$ish_msg); invisible(output$ish_tab)
  })
  cat("OK Allen ISH tab outputs\n")
}

# New preset and the FAQ tab.
stopifnot(length(G$preset_genes("guidage", "mouse")) == 19, "Guidage axonal / migration" %in% names(G$PRESETS))
html <- as.character(G$faq_ui())
stopifnot(grepl(paste0("mailto:", G$CONTACT_EMAIL, "?subject="), html, fixed = TRUE),
          grepl("Nous écrire", html), grepl("issues/new", html), !grepl("<form", html))
testServer(G$server, invisible(output$faq))
cat("OK guidage preset, FAQ\n")
