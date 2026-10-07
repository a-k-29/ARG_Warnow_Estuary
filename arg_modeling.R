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

arg_data = read.csv("./data/stats/ARG_df_filtered_pathogens.csv", row.names = 1)

### prepare data
arg_mat = dcast(arg_data, sample_short ~ Best_Hit_ARO, sum, value.var = "raw_count")
rownames(arg_mat) = arg_mat$sample_short
arg_mat = arg_mat[, -1]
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

global_test_result = test_shape(arg_rel, rowSums(arg_mat), k = 3, nsim = 999)
write.csv(global_test_result, "./data/stats/global_test_result.csv")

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
site_test_results = site_test_results[site_test_results$padj < 0.05, ]
write.csv(site_test_results, "./data/stats/site_test_result.csv")


##############
## resampling test to establish whether the observed distributions of biological 
#properties are significantly over/underrepresented in the core and/or transient fraction

arg_data = read.csv("./data/stats/ARG_df_filtered_pathogens_bins_growth_rate.csv", row.names = 1)
arg_data$pathogen = arg_data$pathogen == "True"


## ---------------------------------------------------------------------------
quantify_properties <- function(arg_df) {
  p <- table(arg_df$Drug.Class)
  p <- p[p > 0] / sum(p)
  dmc <- arg_df$dmc_classification
  c(unique_args        = length(unique(arg_df$Best_Hit_ARO)),
    mean_rel_abundance = mean(arg_df$rel_abundance_ARG_pool, na.rm = TRUE),
    unique_classes     = length(unique(arg_df$Drug.Class)),
    entropy_drug_class = -sum(p * log(p)),
    frac_plasmid       = mean(dmc == "plasmid", na.rm = TRUE),
    frac_virus         = mean(dmc == "prokaryote_virus", na.rm = TRUE),
    frac_pathogen      = sum(arg_df$pathogen)/sum(arg_df$in_bin == "True"),
    mean_growth        = mean(arg_df$growth_rate, na.rm=TRUE)
    )
}

## ---------------------------------------------------------------------------
## ARG-level abundance matching
## ---------------------------------------------------------------------------
## Each ARG gets one abundance value; ARGs are binned by abundance quantiles.
## A null set is drawn by taking, from each bin, as many ARGs as the observed
## set has there -- then ALL rows (contigs) of those ARGs are used.
## This holds abundance fixed, so instance count, contig length and coverage
## are matched on both sides.

make_arg_table <- function(arg_df, n_bins = 10) {
  ab <- tapply(arg_df$rel_abundance_ARG_pool, arg_df$Best_Hit_ARO,
               mean, na.rm = TRUE)
  br <- unique(quantile(ab, seq(0, 1, length.out = n_bins + 1), na.rm = TRUE))
  data.frame(arg = names(ab), abundance = as.vector(ab),
             bin = cut(ab, br, include.lowest = TRUE), row.names = NULL)
}

check_support <- function(arg_tab, focal_args) {
  obs <- table(arg_tab$bin[arg_tab$arg %in% focal_args])
  pool <- table(arg_tab$bin)
  data.frame(bin = names(obs), n_focal = as.vector(obs),
             n_pool = as.vector(pool),
             ratio = round(as.vector(obs) / as.vector(pool), 2))
}

test_property_significance <- function(arg_df, focal_class, iters = 999,
                                       n_bins = 10, matched = TRUE, seed = 1) {
  set.seed(seed)
  focal_rows <- arg_df[arg_df$ARG_class == focal_class, ]
  focal_args <- unique(focal_rows$Best_Hit_ARO)
  observed   <- quantify_properties(focal_rows)
  
  arg_tab <- make_arg_table(arg_df, n_bins)
  need    <- table(arg_tab$bin[arg_tab$arg %in% focal_args])
  
  draw <- function() {
    if (matched) {
      sel <- unlist(lapply(names(need), function(b) {
        pool <- arg_tab$arg[arg_tab$bin == b]
        if (need[[b]] == 0 || !length(pool)) return(character(0))
        sample(pool, min(need[[b]], length(pool)))
      }))
    } else {
      sel <- sample(arg_tab$arg, length(focal_args))
    }
    arg_df[arg_df$Best_Hit_ARO %in% sel, ]
  }
  
  null_mat <- replicate(iters, quantify_properties(draw()))
  
  res <- data.frame(
    property  = names(observed),
    observed  = as.vector(observed),
    null_mean = rowMeans(null_mat, na.rm = TRUE),
    null_lo   = apply(null_mat, 1, quantile, .025, na.rm = TRUE),
    null_hi   = apply(null_mat, 1, quantile, .975, na.rm = TRUE),
    row.names = NULL)
  res$p <- sapply(seq_along(observed), function(i) {
    s <- null_mat[i, ]; s <- s[!is.na(s)]; e <- mean(s)
    (1 + sum(abs(s - e) >= abs(observed[i] - e))) / (length(s) + 1)
  })
  res$padj <- p.adjust(res$p, "BH")
  res
}

## ---------------------------------------------------------------------------
## usage
## ---------------------------------------------------------------------------
res_trans <- test_property_significance(arg_data, "Transient")
res_core  <- test_property_significance(arg_data, "Core")

write.csv(res_trans, "./data/stats/resampling_test_transient.csv")
write.csv(res_core, "./data/stats/resampling_test_core.csv")



