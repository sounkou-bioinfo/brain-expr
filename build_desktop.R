#!/usr/bin/env Rscript
# Builds the desktop app (Electron + webR) and the static web site from app/
# and the atlas stores.
#
# Usage: Rscript build_desktop.R <stores_dir> [win|mac|linux]
#        Rscript build_desktop.R <stores_dir> site     # static site only, in build/site
#
# The app runs R compiled to WebAssembly (shinylive), so the user installs
# nothing. The stores are served next to the app under data/ and read gene by
# gene with HTTP range requests.

args <- commandArgs(trailingOnly = TRUE)
stores <- normalizePath(args[1], mustWork = TRUE)
target <- if (length(args) > 1) args[2] else NULL
atlases <- c("souris_dev", "lamanno2021", "zeisel2018", "braun2023", "velmeshev2023", "mi2018", "keefe2023")

site <- file.path("build", "site")
unlink(site, recursive = TRUE)
shinylive::export("app", site, quiet = TRUE)
for (a in atlases) {
  dir.create(file.path(site, "data", a), recursive = TRUE)
  stopifnot(file.copy(list.files(file.path(stores, a), full.names = TRUE), file.path(site, "data", a)))
}
if (file.exists("docs/walkthrough.mp4")) file.copy("docs/walkthrough.mp4", site)
message("Site: ", site)
if (identical(target, "site")) quit(save = "no")

# Installer version: the v* tag being built (GITHUB_REF_NAME in CI), else the latest tag.
tag <- Sys.getenv("GITHUB_REF_NAME")
if (!grepl("^v[0-9]", tag))
  tag <- tryCatch(system2("git", c("describe", "--tags", "--abbrev=0", "--match", "v*"),
                          stdout = TRUE, stderr = FALSE), error = function(e) "v0.0.0")
version <- sub("^v", "", tag[1])

shinyelectron::build_electron_app(
  config = list(app = list(name = "Brain Gene Expression", version = version)),
  app_dir = site,
  output_dir = file.path("build", "electron-app"),
  app_name = "Brain Gene Expression",
  runtime_strategy = "shinylive",
  platform = target,
  overwrite = TRUE
)
message("Executables: build/electron-app/dist/")
