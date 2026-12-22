## Record and check the R, Bioconductor and package versions used to create
## the intermediate results.
##
## write_session_info() writes a human-readable markdown file. It records the
## packages listed in the `defineAnalysisPackages` chunk of the workflow, the
## packages installed only from GitHub, and all of their (recursive)
## dependencies, using the versions installed in the current library paths.
## Nothing needs to be loaded, so it can be run on its own, e.g. on a server:
##
##   source("scripts/record_session_info.R")
##   write_session_info("F1000-cohortworkflow.Rmd",
##                      "/path/to/intermediate/results/session_info.md")
##
## read_session_info() reads the file back, and compare_session_info()
## compares it with the current R session.

# Packages installed from GitHub, which are not in `analysisPackages`
.githubPackages <- c("miloDE", "Augur")

# Get `analysisPackages` from the workflow's `defineAnalysisPackages` chunk
.workflow_packages <- function(rmd_path) {
  lines <- readLines(rmd_path, warn = FALSE)
  start <- grep("^```\\{r defineAnalysisPackages", lines)
  if (length(start) != 1) stop("Could not find the defineAnalysisPackages chunk in ", rmd_path)
  end <- start + which(grepl("^```\\s*$", lines[(start + 1):length(lines)]))[1]
  env <- new.env()
  eval(parse(text = lines[(start + 1):(end - 1)]), envir = env)
  unique(c(env$analysisPackages, .githubPackages))
}

# Fields read from the installed packages' metadata. installed.packages() is
# used rather than packageDescription(), which fails on a package whose
# DESCRIPTION file cannot be read (as happened on a shared cluster library).
.sourceFields <- c("RemoteType", "RemoteUsername", "RemoteRepo", "RemoteSha",
                   "biocViews", "git_url", "Repository")

# Installed packages, keeping the first copy of each in .libPaths() order
# (the one library() would load)
.installed_db <- function() {
  db <- utils::installed.packages(fields = .sourceFields)
  db[!duplicated(db[, "Package"]), , drop = FALSE]
}

# Where an installed package came from, from a row of .installed_db()
.package_source <- function(row) {
  f <- function(x) if (x %in% names(row) && !is.na(row[[x]])) row[[x]] else NA_character_
  if (identical(f("RemoteType"), "github")) {
    return(sprintf("GitHub %s/%s@%s", f("RemoteUsername"), f("RemoteRepo"),
                   substr(f("RemoteSha"), 1, 7)))
  }
  if (!is.na(f("biocViews")) || !is.na(f("git_url"))) return("Bioconductor")
  if (!is.na(f("Repository"))) return(f("Repository"))
  "other"
}

write_session_info <- function(rmd_path, out_file, run_type = NA_character_) {
  listed <- .workflow_packages(rmd_path)
  db <- .installed_db()
  missing <- setdiff(listed, rownames(db))
  if (length(missing) > 0) {
    warning("Not installed, so not recorded: ", paste(missing, collapse = ", "))
  }
  listed <- intersect(listed, rownames(db))
  deps <- unlist(tools::package_dependencies(
    listed, db = db, which = c("Depends", "Imports", "LinkingTo"), recursive = TRUE))
  base_pkgs <- rownames(db)[!is.na(db[, "Priority"]) & db[, "Priority"] == "base"]
  pkgs <- setdiff(intersect(unique(c(listed, deps)), rownames(db)), c(base_pkgs, "R"))
  pkgs <- pkgs[order(tolower(pkgs))]

  table_lines <- vapply(pkgs, function(p) {
    sprintf("| %s | %s | %s | %s |", p, db[p, "Version"], .package_source(db[p, ]),
            if (p %in% listed) "yes" else "no")
  }, character(1))

  out <- c(
    "# Session information for the intermediate results",
    "",
    paste0("- R version: ", R.version.string),
    paste0("- Bioconductor version: ", as.character(BiocManager::version())),
    paste0("- Platform: ", R.version$platform),
    paste0("- Date: ", format(Sys.Date())),
    paste0("- Run type: ", run_type),
    "",
    "Packages used by the workflow (listed = in the workflow's package list,",
    "otherwise a dependency of one of them):",
    "",
    "| Package | Version | Source | Listed |",
    "|---|---|---|---|",
    unname(table_lines)
  )
  writeLines(out, out_file)
  invisible(out_file)
}

read_session_info <- function(file) {
  lines <- readLines(file, warn = FALSE)
  field <- function(key) {
    hit <- grep(paste0("^- ", key, ": "), lines, value = TRUE)
    if (length(hit) == 0) NA_character_ else sub(paste0("^- ", key, ": "), "", hit[1])
  }
  rows <- grep("^\\| ", lines, value = TRUE)
  rows <- rows[!grepl("^\\| Package \\|", rows)]
  parts <- strsplit(sub("^\\| (.*) \\|$", "\\1", rows), " \\| ")
  packages <- data.frame(
    package = vapply(parts, `[`, "", 1),
    version = vapply(parts, `[`, "", 2),
    source = vapply(parts, `[`, "", 3),
    listed = vapply(parts, `[`, "", 4) == "yes",
    stringsAsFactors = FALSE)
  list(r_version = field("R version"),
       bioc_version = field("Bioconductor version"),
       platform = field("Platform"),
       date = field("Date"),
       run_type = field("Run type"),
       packages = packages)
}

compare_session_info <- function(info) {
  db <- .installed_db()
  pk <- info$packages
  pk$current <- unname(db[match(pk$package, rownames(db)), "Version"])
  pk$current[is.na(pk$current)] <- "not installed"
  pk <- pk[pk$current != pk$version, , drop = FALSE]
  current_bioc <- as.character(BiocManager::version())
  list(r_match = identical(R.version.string, info$r_version),
       current_r = R.version.string,
       bioc_match = identical(current_bioc, info$bioc_version),
       current_bioc = current_bioc,
       mismatched = pk,
       any_mismatch = !identical(R.version.string, info$r_version) ||
         !identical(current_bioc, info$bioc_version) || nrow(pk) > 0)
}
