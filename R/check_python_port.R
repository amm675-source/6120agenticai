# Cross-check: run the authors' own R functions (Module 2, "Functions" section) on a few samples
# and compare with scripts/coherence.py. Run from the repo root after scripts/download_data.sh.
src <- readLines("R/authors_Module2_spatial_coherence_org_zones.R")
start <- grep("^######## Functions", src)
eval(parse(text = src[start:length(src)]))
setwd("data/Inputs")
set.seed(1)
args <- commandArgs(trailingOnly = TRUE)
samples <- if (length(args)) args else c("MGH258", "UKF243")
rand_num <- 100
gen_clusters <- sort(unique(read.csv("../derived/mp_assign_124.csv")$mp))
out <- do.call(rbind, lapply(samples, function(s) {
  spots_positions <- read.csv(paste0("general/GBM_data/", s, "/outs/spatial/tissue_positions_list.csv"), header = FALSE, stringsAsFactors = FALSE)
  row.names(spots_positions) <- spots_positions$V1
  spots_clusters <- na.omit(readRDS(paste0("MP/mp_assign_124/", s, ".rds")))
  colnames(spots_clusters) <- c("barcodes", "spot_type"); spots_clusters$spot_type <- as.character(spots_clusters$spot_type)
  row.names(spots_clusters) <- spots_clusters$barcodes
  nt <- neighbors_table_func(spots_positions, spots_clusters)
  rnt <- lapply(1:rand_num, function(i) {
    new_pos <- sample(spots_positions$V1, length(spots_positions$V1), replace = FALSE)
    pt <- spots_positions; pt$V1 <- new_pos; pt$V2 <- spots_positions[new_pos, "V2"]
    neighbors_table_func(pt, spots_clusters)
  })
  sc <- sapply(gen_clusters, function(cl) {
    if (!(cl %in% spots_clusters$spot_type)) return(NaN)
    pnt <- nt[row.names(nt) %in% spots_clusters$barcodes[spots_clusters$spot_type == cl], ]
    obs <- obs_program_spatial_score(pnt, cl); one <- one_val(dim(pnt)[1]); zero <- zero_val(rnt, spots_clusters, cl)
    obs <- min(max(obs, zero), one); (obs - zero) / (one - zero)
  })
  data.frame(sample = s, mp = gen_clusters, coherence_R = sc)
}))
write.csv(out, "../../results/check_R_coherence.csv", row.names = FALSE)
print(out)
