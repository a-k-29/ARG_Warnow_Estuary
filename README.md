# ARG_Warnow_Estuary
### Repository for storing Python and R scripts for processing and exploring patterns in antibiotic resistance genes distribution in aquatic habitats derived from metagenomic data

This repository contains Python and R scripts used to investigate antibiotic resistance genes (ARGs) identified in metagenomic data. The workflows start at the point where ARGs have been identified on co-assembly-derived contigs respectively the genes annotated on these contigs, and where metagenomic read mapping and genome binning have already been performed.
For a detailed description of these processing steps (Co-assembly, Mapping, Binning), please refer to the associated [repository](https://git.iow.de/bio_inf/IOWseq000042_OTCgenomics_seqs).

To increase confidence in ARG annotation, ARGs were identified using multiple complementary approaches. The [Resistance Gene Identifier](https://github.com/arpcard/rgi) (RGI) was applied to annotate ARGs on genes derived from co-assembly-based contigs as well as on clean metagenomic reads. In addition, [DeepARG](https://github.com/gaarangoa/deeparg) was used to annotate ARGs on co-assembly-derived contigs and their predicted genes (Section [Validation](#validation)).

For general methodological details concerning data processing, ARG normalization and validation, please visit the associated manuscript's "Method" section [Placeholer].

#### Table of Contents
- [Data processing and quantification of RGI-annotated ARGs](#data-processing) 
- [Data Description](#data-description) 
- [Data Exploration](#data-exploration) 
- [Validation](#validation) 

## Data processing and quantification of RGI-annotated ARGs

First, ARGs identified by RGI on genes predicted from co-assembly-derived contigs, together with gene quantification data generated during the metagenomic read-mapping procedure for each co-assembly batch, as well as plasmid and taxonomic classification data, were read in (`ARG_raw_processing_RGI.py`).

The gene quantification data were first processed to obtain a common gene identifier format compatible with the RGI output. The datasets were then merged based on the gene ID, linking ARG annotations to their corresponding gene-level read counts. For each sample, raw ARG counts were normalized by gene length to obtain counts per kilobase. Based on these normalized counts, the relative abundance of each ARG was subsequently calculated in relation to the total ARG gene pool of the respective sample, thereby generating an ARG profile for each sample.

In addition, information on the genetic context of each ARG was assigned based on the contig ID on which the corresponding gene was located. This included classification of the associated sequence as a eukaryotic or prokaryotic chromosome or as a plasmid. Taxonomic information was likewise merged with the ARG data based on the corresponding contig ID.

The resulting ARG profiles, together with their associated genetic-context and taxonomic information, form the basis for the downstream analyses of ARG occurrence, abundance, taxonomic associations, and plasmid association.

As the processing described above was performed separately for each co-assembly batch, the outputs from the individual batches were subsequently merged (`ARG_merge_and_prepare.py`). Using the gene quantification data, the relative abundance of each ARG within the total gene pool was then calculated, providing a measure of the overall abundance of each ARG relative to all genes in the respective sample.

The resulting ARG dataset was additionally linked to the corresponding sample metadata. Finally, the data format was standardized and prepared for downstream analyses, including the conversion of relevant variables into appropriate formats such as `datetime` objects.

Growth rate estimation of the ARG asscoated bins was performed with `estimate_growthrates.R`.

## Data Description

The final dataset based on 518 samples and contained 242 unique ARGs. After filtering out ARG observations with gene-length-normalized counts ≤ 3, the dataset contained a total of 311,507 ARG observations. These ARGs were associated with resistance to 27 distinct drug classes and represented 9 different resistance mechanisms. In total, 4,675 unique prokaryotic lineages carrying these ARGs were detected.

## Data Exploration

To make the steps in our repository transparent, a test dataset (`ARG_test_dataset.csv`) was created, which can be used to replicate the visualization code (PLACEHOLDER). The test dataset contains the same columns that the actual ARG dataset would have after the processing steps in `ARG_raw_processing_RGI.py` and `ARG_merge_and_prepare.py`.
(TODO)

## Validation

To statistically validate our results, we applied a null model analysis, in which we simulated ARG count matrices under the assumption that ARG relative abundances follow a log-normal distribution and that detection arises solely from random read sampling (multinomial sampling, 999 simulations, same number of samples and sequencing depth as the observed data). From these simulations, we derived the expected fractions of core and rare ARGs (thresholds of 95% and 5% of samples, ≥ 3 reads for detection) and compared them with the observed fractions, globally and per sampling location. To test whether core and transient ARGs differ in their properties beyond what their abundance alone would predict, we compared properties such as plasmid association, multidrug resistance, drug class richness and entropy, and pathogen association and mean growth rate of each fraction against random ARG sets matched for abundance. P-values were corrected for multiple testing (`modeling_RGI_coass.R`). The analysis was repeated with the co-assembly-based RGI annotation, the read-based RGI annotation and deepARG to ensure that the results do not depend on a specific annotation approach (`validation_reads.R`,`validation_deepARG.R`).
