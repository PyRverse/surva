# Called by combat_speed.py with the folder that holds its simulated data.
suppressPackageStartupMessages(library(sva))
folder <- commandArgs(trailingOnly = TRUE)
data <- matrix(readBin(file.path(folder, "data.bin"), "double", 4e6), 20000)
peak <- function() as.numeric(sub("\\D*(\\d+).*", "\\1",
    grep("VmHWM", readLines("/proc/self/status"), value = TRUE))) / 1024
before <- peak()
seconds <- replicate(3, system.time(utils::capture.output(corrected <<- suppressMessages(
    ComBat(data, rep(1:4, 50), mod = cbind(rep(0:1, each = 100))))))[["elapsed"]])
cat("sva seconds", round(seconds, 2), "extra peak MB", round(peak() - before), "\n")
writeBin(as.double(corrected), file.path(folder, "corrected.bin"))
