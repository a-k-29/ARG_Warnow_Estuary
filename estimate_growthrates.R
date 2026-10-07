###look up bins from contigs and pu this information into the ARG table
arg_df = read.csv("./data/stats/ARG_df_filtered_pathogens.csv", row.names = 1)
arg_df$bin_batch = sapply(strsplit(arg_df$Geneid_full, "_"), function(x) paste(x[1], "samples", x[2], sep = "_"))
arg_df$bin_id = NA

bin_mapping_folder = "./data/genomes/bins_unrefined/"

counter =  1
for (bin_batch in unique(arg_df$bin_batch)){
  print(paste(counter, length(unique(arg_df$bin_batch)), bin_batch))
  binning_results_file = read.csv(paste0(bin_mapping_folder, bin_batch, "/binning_results.txt"), sep = "\t", header=F, row.names = 1)
  subset_arg_df = arg_df[arg_df$bin_batch == bin_batch, ]
  arg_df[rownames(subset_arg_df), "bin_id"] = binning_results_file[subset_arg_df$contig_name, ]
  counter = counter + 1
}

##save this file
write.csv(arg_df, "./data/stats/ARG_df_filtered_pathogens_bins.csv")

##create a list of files to copy from the bio server
arg_df = read.csv("./data/stats/ARG_df_filtered_pathogens_bins.csv")

unique_bins = unique(arg_df$bin_id)
unique_bins = unique_bins[!is.na(unique_bins)]
ffn_files = sapply(strsplit(unique_bins, "_"), 
            function(x) paste0(x[1], "_samples_", x[2], "/", x[1], "_", x[2], "_bin_", x[4], "/", x[1], "_", x[2], "_bin_", x[4], ".ffn" ))
tsv_files = sapply(strsplit(unique_bins, "_"), 
                   function(x) paste0(x[1], "_samples_", x[2], "/", x[1], "_", x[2], "_bin_", x[4], "/", x[1], "_", x[2], "_bin_", x[4], ".tsv" ))

write.table(c(tsv_files, ffn_files), "./data/stats/bin_ffn_files_list.csv", row.names=F, col.names=F, quote = F)


##calculate growth rates
library(Biostrings)
library(gRodon)
library(future.apply)

extract_growth_rate <- function(ffn_file) {
  tsv_file <- sub("\\.ffn$", ".tsv", ffn_file)
  bin <- sub("\\.ffn$", "", basename(ffn_file))
  
  tryCatch({
    genes <- readDNAStringSet(ffn_file)
    ann <- read.delim(tsv_file, comment.char = "#", header = FALSE, quote = "",
                      col.names = c("contig","type","start","stop","strand",
                                    "locus_tag","gene","product","dbxrefs"))
    cds <- ann[ann$type == "cds", ]
    
    ids <- sub(" .*", "", names(genes))
    keep <- ids %in% cds$locus_tag
    genes <- genes[keep]
    ids <- ids[keep]
    
    is_ribo <- grepl("ribosomal (subunit )?protein [a-z]{0,2}[SL][0-9]+",
                     cds$product, ignore.case = TRUE) &
      !grepl("transferase|methyl|modification|hydroxylase",
             cds$product, ignore.case = TRUE)
    highly_expressed <- ids %in% cds$locus_tag[is_ribo]
    
    out <- as.data.frame(predictGrowth(genes, highly_expressed, mode = "full"))
    cbind(bin = bin, out, n_highly_expressed = sum(highly_expressed), error = NA)
  }, error = function(e) {
    data.frame(bin = bin, error = conditionMessage(e))
  })
}

base_folder <- "./data/genomes/"
ffn_files <- Sys.glob(file.path(base_folder, "*/*/*.ffn"))

plan(multisession, workers = parallel::detectCores() - 1)
results <- future_lapply(ffn_files, extract_growth_rate)
collected_growth_rates <- dplyr::bind_rows(results)

## save this file
write.csv(collected_growth_rates, "./data/stats/bin_growth_rates.csv")

## put the information in the ARG table
collected_growth_rates = read.csv("./data/stats/bin_growth_rates.csv", row.names = 1)
arg_df = read.csv("./data/stats/ARG_df_filtered_pathogens_bins.csv")

rownames(collected_growth_rates) = collected_growth_rates$bin

##apply some cutoffs to remove nonsensical values
collected_growth_rates = collected_growth_rates[collected_growth_rates$d > 0.166, ]
collected_growth_rates = collected_growth_rates[collected_growth_rates$d < 30, ]

collected_growth_rates = collected_growth_rates[collected_growth_rates$n_highly_expressed > 10, ]
collected_growth_rates = collected_growth_rates[collected_growth_rates$n_highly_expressed < 65, ]

arg_df$growth_rate = collected_growth_rates[arg_df$bin_id, "d" ]
write.csv(arg_df, "./data/stats/ARG_df_filtered_pathogens_bins_growth_rate.csv")


