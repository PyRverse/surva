# Called by combatseq_speed.py with the folder that holds its simulated counts.
suppressPackageStartupMessages(library(sva))
folder <- commandArgs(trailingOnly = TRUE)
counts <- matrix(readBin(file.path(folder, "counts.bin"), "integer", 2e6), 20000)
memory <- function(field) as.numeric(sub("\\D*(\\d+).*", "\\1",
    grep(field, readLines("/proc/self/status"), value = TRUE))) / 1024
invisible(gc())
cat("5", file = "/proc/self/clear_refs")  # Forget the peak of reading the counts.
before <- memory("VmRSS")
seconds <- replicate(3, system.time(utils::capture.output(corrected <<- suppressMessages(
    ComBat_seq(counts, rep(1:4, 25), group = rep(0:1, each = 50)))))[["elapsed"]])
cat("sva seconds", round(seconds, 1), "extra peak MB", round(memory("VmHWM") - before), "\n")
writeBin(as.double(corrected), file.path(folder, "corrected.bin"))
