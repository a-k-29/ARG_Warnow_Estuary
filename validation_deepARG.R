###############################################################################
### Script for repeating null model analyses with deepARG based annotations ###
###############################################################################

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
  lam <- outer(depth, p)                        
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
## Load deepARG count matrix
deep <- read.csv("sample_vs_args_per_cell_with_bins_with_tax_deepARG_growth_rate.csv", check.names = FALSE)

## Apply the same probability threshold as before to test whether the filtering was working
deep$probability <- as.numeric(as.character(deep$probability))
deep <- deep[!is.na(deep$probability) & deep$probability >= 0.8, ]

## Keep only the regular M samples (exclude T samples)
deep$sample_short <- as.character(deep$sample_short)
deep <- deep[grepl("^s[0-9]{1,2}M", deep$sample_short), ]

deep <- deep[, colnames(deep) != "", drop = FALSE]     # remove empty index column
colnames(deep)[colnames(deep) == "X.ARG"] <- "ARG_name"
colnames(deep)  

## Prepare ARG names and normalized values
deep$ARG_name <- trimws(as.character(deep$ARG_name))
deep$normalized <- as.numeric(as.character(deep$normalized))

head(deep) 

## Remove rows with missing sample IDs, ARG names or normalized values
deep <- deep[
  !is.na(deep$sample_short) &
    deep$sample_short != "" &
    !is.na(deep$ARG_name) &
    deep$ARG_name != "" &
    !is.na(deep$normalized),
]

## Remember all eligible samples before applying the >3 filter
sample_levels <- unique(deep$sample_short)

## Keep only contig-level normalized values > 3
n_before <- nrow(deep)

deep <- deep[deep$normalized >= 3, ]

## Preserve all eligible samples, including samples with no retained ARGs
deep$sample_short <- factor(
  deep$sample_short,
  levels = sample_levels
)

deep$ARG_name <- factor(
  deep$ARG_name,
  levels = sort(unique(deep$ARG_name))
)

## Sum normalized values per sample x ARG
arg_mat <- xtabs(
  normalized ~ sample_short + ARG_name,
  data = deep,
  drop.unused.levels = FALSE
)

## Convert to numeric matrix
arg_mat <- as.matrix(arg_mat)
storage.mode(arg_mat) <- "numeric"

print(dim(arg_mat))
print(arg_mat)


## Basic checks
if (anyNA(arg_mat)) {
  stop("Missing values found in ARG count matrix.")
}

if (any(arg_mat < 0)) {
  stop("Negative counts found.")
}

## Check sample rows
if (any(rowSums(arg_mat) == 0)) {
  stop("At least one sample has zero ARG entry.")
}

## Relative ARG abundance per sample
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
  "deepARG_based_global_test_result.csv",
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

print(site_test_results)
##############
## resampling test to establish whether the observed distributions of biological 
#properties are significantly over/underrepresented in the core and/or transient fraction

##############
## resampling test (deepARG)
##  (a) all ARGs:      unique_args, mean_rel_abundance, unique_classes, entropy, frac_plasmid, frac_virus
##  (b) ARGs in bins:  frac_pathogen (+ mean_growth, sobald growth_rate vorhanden)

## prepare column names
COL_ARG   <- "ARG_name"
COL_CLASS <- "predicted_ARG.class"
COL_ABUND <- "ARG_relative_abundance"

## load data with pathogen annotations
arg_data_pathogen <- read.csv(
  "ARG_df_filtered_pathogens_deepARG.csv",
  row.names = 1
)
colnames(arg_data_pathogen)[colnames(arg_data_pathogen) == "X.ARG"] <- "ARG_name"
head(arg_data_pathogen)


## Add growth rates from deep to pathogen dataset

## Check that the matching columns exist
stopifnot(all(c("ARG_name", "Geneid_full", "growth_rate") %in% colnames(deep)))
stopifnot(all(c("ARG_name", "Geneid_full") %in% colnames(arg_data_pathogen)))

## Prepare growth rate lookup (one value per ARG-host association)
growth_lookup <- unique(
  deep[, c("ARG_name", "Geneid_full", "growth_rate")]
)

growth_lookup$growth_rate <- as.numeric(
  as.character(growth_lookup$growth_rate)
)

growth_lookup <- growth_lookup[
  !is.na(growth_lookup$Geneid_full) &
    growth_lookup$Geneid_full != "" &
    !is.na(growth_lookup$growth_rate),
]

## Check whether each ARG-host association has only one growth rate
check_gr <- aggregate(
  growth_rate ~ ARG_name + Geneid_full,
  data = growth_lookup,
  FUN = function(x) length(unique(x))
)

stopifnot(all(check_gr$growth_rate == 1))

deep$ARG_name <- trimws(as.character(deep$ARG_name))
deep$Geneid_full <- trimws(as.character(deep$Geneid_full))

arg_data_pathogen$ARG_name <- trimws(as.character(arg_data_pathogen$ARG_name))
arg_data_pathogen$Geneid_full <- trimws(as.character(arg_data_pathogen$Geneid_full))

## Merge growth rates into pathogen dataset
arg_data_pathogen <- merge(
  arg_data_pathogen,
  growth_lookup,
  by = c("ARG_name", "Geneid_full"),
  all.x = TRUE
)

## Check
summary(arg_data_pathogen$growth_rate)
sum(!is.na(arg_data_pathogen$growth_rate))

print(any(arg_data_pathogen$probability < 0.8, na.rm = TRUE))


colnames(arg_data_pathogen)[colnames(arg_data_pathogen) == "X.ARG"] <- "ARG_name"
arg_data_pathogen$ARG_name <- trimws(as.character(arg_data_pathogen$ARG_name))
arg_data_pathogen$pathogen <- as.logical(arg_data_pathogen$pathogen)
arg_data_pathogen$in_bin   <- as.logical(arg_data_pathogen$in_bin)
arg_data_pathogen$ARG_class[arg_data_pathogen$ARG_class == "Rare"] <- "Transient"

## gleiche Filter wie beim globalen Test (probability, nur M-Proben, normalized > 3)
arg_data_pathogen <- arg_data_pathogen[
  arg_data_pathogen$probability >= 0.8 &
    grepl("^s[0-9]{1,2}M", arg_data_pathogen$sample_short) &
    arg_data_pathogen$counts_normalized_gene_length > 3, ]

## Keep only ARGs associated with binned genomes
arg_data_gr_only <- arg_data_pathogen[
  arg_data_pathogen$in_bin == TRUE &
    !is.na(arg_data_pathogen$growth_rate) &
    !is.na(arg_data_pathogen$Geneid_full) &
    arg_data_pathogen$Geneid_full != "",
]

prev <- colMeans(arg_mat > 0)
cls  <- ifelse(prev >= .95, "Core", ifelse(prev <= .05, "Transient", "Intermediate"))
cls_py <- tapply(arg_data_pathogen$ARG_class, arg_data_pathogen$ARG_name, function(x) x[1])
table(Python = cls_py[names(cls)], R = cls, useNA = "ifany")

## keep only needed columns
keep <- intersect(c("ARG_name", "ARG_class", "Geneid_full", "predicted_ARG.class", "dmc_classification",
                    "ARG_relative_abundance", "pathogen", "in_bin", "growth_rate"),
                  colnames(arg_data_pathogen))
arg_data_pathogen <- arg_data_pathogen[, keep]

table(arg_data_pathogen$ARG_class)
table(arg_data_pathogen$in_bin)
table(arg_data_pathogen$dmc_classification)      

quantify_properties <- function(arg_df, set = c("all", "bin")) {
  set <- match.arg(set)
  
  if (set == "all") {
    
    p <- table(arg_df[[COL_CLASS]])
    p <- p[p > 0] / sum(p)
    
    dmc <- arg_df$dmc_classification
    
    c(
      unique_args        = length(unique(arg_df[[COL_ARG]])),
      mean_rel_abundance = mean(arg_df[[COL_ABUND]], na.rm = TRUE),
      unique_classes     = length(unique(arg_df[[COL_CLASS]])),
      entropy_drug_class = -sum(p * log(p)),
      frac_plasmid       = mean(dmc == "plasmid", na.rm = TRUE),
      frac_virus         = mean(dmc == "prokaryote_virus", na.rm = TRUE)
    )
    
  } else {
    
    out <- c(
      frac_pathogen = sum(arg_df$pathogen, na.rm = TRUE) /
        sum(arg_df$in_bin, na.rm = TRUE)
    )
    
    if ("growth_rate" %in% colnames(arg_df)) {
      
      # One growth rate per ARG-host association
      gr <- unique(
        arg_df[
          !is.na(arg_df$growth_rate) &
            !is.na(arg_df$Geneid_full) &
            arg_df$Geneid_full != "",
          c("ARG_name", "Geneid_full", "growth_rate")
        ]
      )
      
      # Average host growth rate per ARG
      gr_per_arg <- tapply(
        gr$growth_rate,
        gr$ARG_name,
        mean,
        na.rm = TRUE
      )
      
      # Mean across ARGs (each ARG receives equal weight)
      out <- c(
        out,
        mean_growth = mean(gr_per_arg, na.rm = TRUE)
      )
    }
    
    out
  }
}

######
make_arg_table <- function(arg_df, n_bins = 10) {
  ab <- tapply(arg_df[[COL_ABUND]], arg_df[[COL_ARG]], mean, na.rm = TRUE)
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

test_property_significance <- function(arg_df, focal_class, set = c("all", "bin"),
                                       iters = 999, n_bins = 10, matched = TRUE, seed = 1) {
  set <- match.arg(set)
  set.seed(seed)
  focal_rows <- arg_df[arg_df$ARG_class == focal_class, ]
  focal_args <- unique(focal_rows[[COL_ARG]])
  observed   <- quantify_properties(focal_rows, set)
  
  message(focal_class, " (", set, "): ", length(focal_args), " focal ARGs, ",
          nrow(focal_rows), " rows, pool = ", length(unique(arg_df[[COL_ARG]])), " ARGs")
  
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
    arg_df[arg_df[[COL_ARG]] %in% sel, ]
  }
  
#######
  null_mat <- matrix(replicate(iters, quantify_properties(draw(), set)),
                     nrow = length(observed))
  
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

## run models
run_both_models <- function(arg_data, focal_class, iters = 999) {
  res_all <- test_property_significance(arg_data, focal_class, set = "all", iters = iters)
  arg_bin <- arg_data[which(arg_data$in_bin), ]
  res_bin <- test_property_significance(arg_bin, focal_class, set = "bin", iters = iters)
  
  res_all$model <- "all ARGs"
  res_bin$model <- "ARGs in bins"
  res <- rbind(res_all, res_bin)
  res$padj <- p.adjust(res$p, "BH")   # BH over all properties of ARG class
  res
}

## first a test run, then the actual modeling
system.time(test <- run_both_models(arg_data_pathogen, "Core", iters = 10))
print(test)

res_trans <- run_both_models(arg_data_pathogen, "Transient")
res_core  <- run_both_models(arg_data_pathogen, "Core")
print(res_trans)
print(res_core)
