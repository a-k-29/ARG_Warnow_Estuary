################################################################################
### Script for repeating null model analyses with RGI read based annotations ###
################################################################################

library(reshape2)

translate_locations = function(vector_of_locations){
  
  translator= list("08"=1, "09"=2, "10"=3, "11"=4, "13"=5, "14"=6, "15"=7, 
                   "07"=8, "06"=9, "04"=10)
  output = c()
  vector_of_locations = as.character(vector_of_locations)
  for (loc in vector_of_locations){
    output = c(output, translator[[loc]])
  }
  return(output)
}

null_q <- function(rel, depth, k = 2, detect_rel = NULL) {
  stopifnot(length(depth) == nrow(rel), all(depth > 0))
  p   <- colSums(rel * depth) / sum(depth)       # depth-weighted mean = pooled
  lam <- outer(depth, p)                         # expected reads, samples x ARGs
  kk  <- .kvec(depth, k, detect_rel)
  1 - ppois(kk - 1, lam)                         # kk recycles down columns
}

.kvec <- function(depth, k, detect_rel) {
  if (!is.null(detect_rel)) pmax(1, ceiling(detect_rel * depth)) else
    rep(k, length(depth))
}

observed_det <- function(rel, depth, k = 2, detect_rel = NULL) {
  kk <- .kvec(depth, k, detect_rel)
  (rel * depth) >= kk - 1e-9                     # tolerance for float rounding
}

draw_null <- function(q) matrix(rbinom(length(q), 1, q), nrow(q), ncol(q))

###############
##load the data

## Load read-based count matrix

arg_mat <- read.delim(
  "C:/Users/akujat/OneDrive/Desktop/phd_partII/Antibiotica_Resistance_Genes/Outputs/read_based_validation/arg_count_matrix_80.tsv",
  row.names = 1,
  check.names = FALSE
)

print(arg_mat)

## Convert to numeric matrix
arg_mat <- as.matrix(arg_mat)
storage.mode(arg_mat) <- "numeric"

## Basic checks
if (anyNA(arg_mat)) {
  stop("Missing values found in ARG count matrix.")
}

if (any(arg_mat < 0)) {
  stop("Negative read counts found.")
}

## Check sample rows
if (any(rowSums(arg_mat) == 0)) {
  stop("At least one sample has zero ARG-mapped reads.")
}

## Relative ARG read abundance per sample
arg_rel <- arg_mat / rowSums(arg_mat)

############### 
# global analysis: are the core/transient groups overrepresented?

test_shape <- function(rel, depth, k = 2, detect_rel = NULL, nsim = 999,
                       core = .95, tran = .05) {
  q   <- null_q(rel, depth, k, detect_rel)
  obs <- colMeans(observed_det(rel, depth, k, detect_rel))
  f   <- function(o) c(core = mean(o >= core), mid = mean(o > tran & o < core),
                       transient = mean(o <= tran))
  sim <- t(replicate(nsim, f(colMeans(draw_null(q)))))
  fo  <- f(obs)
  # Number of unique ARGs per prevalence group
  
  n_core <- sum(obs >= 0.95)
  n_rare <- sum(obs <= 0.05)
  n_intermediate <- sum(obs > 0.05 & obs < 0.95)
  
  cat("Core ARGs:", n_core, "\n")
  cat("Rare ARGs:", n_rare, "\n")
  cat("Intermediate ARGs:", n_intermediate, "\n")
  
  data.frame(stat = names(fo), observed = fo,
             null_mean = colMeans(sim),
             null_lo = apply(sim, 2, quantile, .025),
             null_hi = apply(sim, 2, quantile, .975),
             p = sapply(seq_along(fo), function(i) {
               s <- sim[, i]
               (1 + sum(abs(s - mean(s)) >= abs(fo[i] - mean(s)))) / (nsim + 1)
             }),
             row.names = NULL)
 
}

global_test_result <- test_shape(
  arg_rel,
  rowSums(arg_mat),
  k = 3,
  nsim = 999
)

global_test_result$padj <- p.adjust(global_test_result$p, method = "BH")

write.csv(
  global_test_result,
  "C:/Users/akujat/OneDrive/Desktop/phd_partII/Antibiotica_Resistance_Genes/Data/rgi_reads/read_based_val_R/read_based_global_test_result.csv",
  row.names = FALSE
)

print(global_test_result)
##TODO: Print out number of core and rare unique args
###############
## analysis per site

test_site_representation <- function(rel, depth, site, k = 2, detect_rel = NULL,
                                     core = .95, tran = .05, nsim = 999) {
  q    <- null_q(rel, depth, k, detect_rel)
  det  <- observed_det(rel, depth, k, detect_rel)
  prev <- colMeans(det)
  cls  <- ifelse(prev >= core, "core", ifelse(prev <= tran, "transient", "mid"))
  site <- as.character(site); sites <- sort(unique(site))
  S <- nrow(det)
  
  res <- list()
  for (cl in c("core", "transient")) {
    gs <- which(cls == cl & colSums(det) > 0)
    if (!length(gs)) next
    
    ## observed: detections of this class per site
    obs <- tapply(rowSums(det[, gs, drop = FALSE]), site, sum)[sites]
    
    ## expected under H0: each ARG's n_g detections allocated by q
    w   <- sweep(q[, gs, drop = FALSE], 2, colSums(q[, gs, drop = FALSE]), "/")
    n_g <- colSums(det[, gs, drop = FALSE])
    expd <- tapply(as.vector(w %*% n_g), site, sum)[sites]
    
    ## null distribution: weighted sampling without replacement per ARG
    sim <- replicate(nsim, {
      hit <- integer(S)
      for (j in seq_along(gs)) {
        idx <- sample.int(S, n_g[j], prob = q[, gs[j]])
        hit[idx] <- hit[idx] + 1L
      }
      tapply(hit, site, sum)[sites]
    })
    sim <- matrix(sim, nrow = length(sites))
    
    p <- sapply(seq_along(sites), function(i) {
      s <- sim[i, ]; e <- mean(s)
      (1 + sum(abs(s - e) >= abs(obs[i] - e))) / (nsim + 1)
    })
    res[[cl]] <- data.frame(class = cl, site = sites, n_samples = as.vector(table(site)[sites]),
                            observed = as.vector(obs), expected = round(as.vector(expd), 1),
                            ratio = round(as.vector(obs / expd), 2), p = p)
  }
  out <- do.call(rbind, res); rownames(out) <- NULL
  out$padj <- p.adjust(out$p, "BH")
  out
}

site_test_results <- test_site_representation(arg_rel, rowSums(arg_mat), 
                                              translate_locations(substr(rownames(arg_mat), 2, 3)), 
                                              k=3, nsim = 999)
#site_test_results = site_test_results[site_test_results$padj < 0.05, ]
#write.csv(site_test_results, "./data/stats/site_test_result.csv")

print(site_test_results)