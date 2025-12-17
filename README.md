# ARG_Baltic_Coast
### Repository for storing Python scripts for processing and exploring patterns in antibiotic resistance genes distribution in aquatic habitats derived from metagenomic data

#### Table of Contents
[Data Description](#data-description)

[Data Processing](#data-processing)

[Data Exploration](#data-exploration)

## Data Description
Metagenomic sequencing was performed for a total of 522 water samples from the Warnow Estuary and the southern Baltic Sea coast (10 locations, 1 sample per week from Apri 2022- April 2023. The optimal sequencing depth was determined in a preceding pilot study.

Quality filtering and trimming steps using bbduk and clumpify) included adapter and PhiX removal, quality trimming, and the removal of duplicate reads. The clean reads were then grouped into batches according to sample affiliation. These batches were defined based on sampling location and calendar season and were used for performing a co-assembly. To validate this location–season grouping, a clustering analysis was performed using Simka. Co-assembly for each location–season batch was carried out using MEGAHIT.

Protein-coding genes were predicted on the resulting contigs using Prodigal. Antibiotic resistance genes (ARGs) were subsequently annotated using RGI (Resistance Gene Identifier). ARG abundances per sample were quantified by mapping reads back to the annotated contigs using Bowtie2.

## Data Processing
Only "perfect" and "strict" matches from the RGI output were used for downstream analysis. Mapping counts, combined with the RGI annotations, were first normalized by gene length to account for varying sequencing depth. These normalized values were then used to calculate relative abundances per sample.

To estimate gene copies per cell (per-cell normalized abundance), we followed the approach described by [Salazar et al., 2019](https://www.sciencedirect.com/science/article/pii/S009286741931164X). For each sample, the median coverage of 10 single-copy housekeeping genes was calculated and summed per contig. These median values were then used to normalize raw counts, providing an approximate estimate of gene copies per ARG per cell.

## Data Exploration
The final dataset contained 243 unique ARGs, with a total of 825,032 ARG occurrences. These ARGs encoded resistances for 49 unique drug classes across 9 distinct resistance mechanisms. In total, 4,757 unique prokaryotic lineages carrying these ARGs were detected.

To provide a first, broader overview of the data, we plotted the top 10 ARGs per location over the sampling year, their weekly distribution, and the top 10 ARG-carrying organisms per location averaged across the year (visualizing_basics.py).
