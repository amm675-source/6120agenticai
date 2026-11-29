# Convert the authors' .rds spot labels and metaprogram gene lists to CSV for the Python scripts.
# Run from the repo root after scripts/download_data.sh.
setwd("data/Inputs"); dir.create("../derived", showWarnings = FALSE)
s <- read.delim("general/GBM_samples.txt", header = FALSE)$V1
out <- do.call(rbind, lapply(s, function(x) {
  d <- readRDS(paste0("MP/mp_assign_124/", x, ".rds"))
  data.frame(sample = x, barcode = d[[1]], mp = as.character(d[[2]]))
}))
write.csv(out, "../derived/mp_assign_124.csv", row.names = FALSE)
mp <- readRDS("MP/clean_spatial_gbm_metaprograms_124.rds")
write.csv(do.call(rbind, lapply(names(mp), function(n) data.frame(mp = n, gene = mp[[n]]))),
          "../derived/metaprogram_genes.csv", row.names = FALSE)
cat(nrow(out), "labelled spots in", length(s), "samples\n")
