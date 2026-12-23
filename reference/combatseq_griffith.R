# Run ComBat_seq on the GSE48035 counts of the Griffith Lab course. See
# docs/combatseq-protocol.md.
# Usage, from the repository root:
#   Rscript --vanilla reference/combatseq_griffith.R <counts.tsv> <new-directory> [<library>]
# With a library that holds edgeR 5.0.1, nothing is reordered. The outputs hold expression
# data. Write them to a temporary directory only.
arguments <- commandArgs(trailingOnly = TRUE)
stopifnot(length(arguments) %in% 2:3)
newer <- length(arguments) == 3L
if (newer) .libPaths(c(arguments[3], .libPaths()))
suppressPackageStartupMessages({library(edgeR); library(sva)})
stopifnot(getRversion() == "4.6.1", packageVersion("sva") == "3.60.0",
          packageVersion("edgeR") == if (newer) "5.0.1" else "4.10.7",
          packageVersion("jsonlite") == "2.0.0")
source("reference/combatseq_record.R")
digest <- substr(system2("sha256sum", shQuote(arguments[1]), stdout = TRUE), 1, 64)
stopifnot(digest == "1ae6f42ec78244fdd1e176a4cce212a65f108ac0039635a0fc51752c937aabf4")
table <- read.delim(arguments[1], as.is = TRUE)
counts <- unname(as.matrix(table[, 3:18]))
stopifnot(identical(dim(counts), c(17302L, 16L)), is.integer(counts))
batch <- rep(c("Ribo", "Poly"), each = 8)
group <- rep(rep(c("UHR", "HBR"), each = 4), 2)
stopifnot(dir.create(arguments[2]))

cases <- list()
for (name in c("no_group", "group", "group_ignored")) {
    biology <- if (name != "no_group") group
    full_mod <- name != "group_ignored"
    result <- run_combatseq(counts, batch, biology, NULL, full_mod)
    changed <- NULL
    if (!newer) {
        set.seed(310841)
        changed <- reordered_changes(5L, result, counts, batch, biology, NULL, full_mod)
    }
    writeBin(as.double(result$corrected), file.path(arguments[2], paste0(name, ".bin")),
             size = 8, endian = "little")
    result$corrected <- NULL
    cases[[name]] <- c(result, list(R_reordered = changed))
    cat(sprintf("%s: %.1f s\n", name, result$seconds))
}
versions <- lapply(c(sva = "sva", edgeR = "edgeR", limma = "limma", jsonlite = "jsonlite"),
                   function(name) as.character(packageVersion(name)))
jsonlite::write_json(list(R = as.character(getRversion()), packages = versions,
                          input_sha256 = digest, cases = cases),
    file.path(arguments[2], "griffith.json"), digits = 17, auto_unbox = TRUE, null = "null",
    matrix = "rowmajor")
