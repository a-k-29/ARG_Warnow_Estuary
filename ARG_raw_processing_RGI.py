###########################################
### Main script for processing ARG data ###
###########################################

## This script:
    # reads in the gene quantifications from the mapping procedure per co-assembly batch (dir_in_feature_counts)
    # reads in the output of the ARG annotation tool RGI (on genes annotated based on co-assembly-derived contigs)
       # (dir_in_rgi_output)
    # reads in plasmid and taxonomy classification datasets (dir_in_plasmid_classification, dir_in_taxonomy)
    # processes feature counts for adding a gene ID to obtain a common format with RGI output
    # merges information from feature counts with RGI identified ARGs based on the gene ID
        # generates an ARG profile per sample
        # normalizes raw counts with gene length to obtain counts per kilobase
        # calculates relative abundance per sample

## Import packages
import pandas as pd
import re
import os
pd.set_option('display.max_columns', None)
pd.set_option('display.max_rows', None)

## Define data directory and output folder paths
dir_in_rgi_output = 'Data/rgi_proteins/rgi_proteins_winter'
dir_in_feature_counts = 'Data/gene_quantification/gene_quantification_winter'
dir_in_plasmid_classification = 'Data/rgi_proteins/rgi_proteins_plasmid/rgi_proteins_plasmid_winter'
dir_in_taxonomy = 'Data/rgi_proteins/rgi_proteins_tax/rgi_proteins_tax_winter'
output_folder = 'Data/'

## Define functions
 # process_feature_counts()
def process_feature_counts(feature_counts_dir):
    '''
    # reads in feature counts files derived from mapping procedure
    # adds the gene ID to get a common format
    # extracts co assembly batch name from file name
    # output: dictionary with raw gene counts {batch_id: DataFrame}
    '''
    feature_counts_by_batch = {}

    for file in os.listdir(feature_counts_dir):
        if not file.endswith('.txt'):
            continue

        filepath = os.path.join(feature_counts_dir, file)

        try:
            # header starts in row 2
            df = pd.read_csv(filepath, sep='\t', header=1)
        except pd.errors.ParserError as e:
            print(f'Error when parsing file {file}: {e}')
            continue
        except Exception as e:
            print(f'Error when reading file {file}: {e}')
            continue
        try:
            # Built full gene id for merging with rgi
            df['Geneid_suffix'] = df['Geneid'].apply(lambda x: '_'.join(x.split('_')[1:]))
            df['contig_name'] = df['Chr']
            df['Geneid_full'] = df['Chr'] + '_' + df['Geneid_suffix']
        except Exception as e:
            print(f'error when building gene id in {file}: {e}')
            continue

        # extract batch id from file name
        match = re.search(r'(autumn|winter|spring|summer)_samples_\d+', file)
        if not match:
            print(f'no valid batch id in {file}')
            continue

        batch_id = match.group()
        df['batch_id'] = batch_id

        # save df within the dictionary
        feature_counts_by_batch[batch_id] = df

        # print check
        print(f'Read in: {file} – {df.shape[0]:,} Gene')
        print('Feature counts head', df.head(2))

    return feature_counts_by_batch

 # merge_counts_with_rgi()
def load_rgi_outputs_clean(rgi_dir):
    '''
    # read in RGI output
    # filters for 'perfect' and 'strict' matches
    # removes '#' out of the ORF_id to obtain a gene ID matching the feature counts gene IDs
    # output: dictionary {batch_id: DataFrame} with annotations (ARO term, drug Class, resistance Mechanism)
    '''
    rgi_by_batch = {}

    for file in os.listdir(rgi_dir):
        if not file.endswith('.txt'):
            continue

        filepath = os.path.join(rgi_dir, file)
        try:
            df = pd.read_csv(filepath, sep='\t')
        except Exception as e:
            print(f'Error when reading {file}: {e}')
            continue

        # remove '#' after ORF_ID (= full gene id in feature counts file)
        df['Geneid_full'] = df['ORF_ID'].str.split('#').str[0].str.strip()

        # filter for "perfect" and "strict" matches
        df = df[df['Cut_Off'].isin(['Perfect', 'Strict'])]

        # extract batch id
        match = re.search(r'(autumn|winter|spring|summer)_samples_\d+', file)
        if not match:
            print(f'No valid batch_id in: {file}')
            continue

        batch_id = match.group()
        df['batch_id'] = batch_id

        # choose columns of interest
        rgi_by_batch[batch_id] = df[['Geneid_full', 'Best_Hit_ARO', 'batch_id', 'Drug Class', 'Resistance Mechanism']]

        # check basics
        print(f'RGI output: {file} – {df.shape[0]:,} ARGs')
        print('RGI head:', df.head(2))
    return rgi_by_batch

 # load_plasmid()
def load_plasmid(plasmid_dir):
    '''
    # reads in plasmid information per contig ID
    # output: dictionary {batch_id: DataFrame} with classifications
    # prokaryotic (prokaryotic chromosome) | eukaryotic (eukaryotic chromosome) | plasmid | prokaryotic virus
    '''
    classification_by_batch = {}

    for file in os.listdir(plasmid_dir):
        if not file.endswith('.txt'):
            continue

        filepath = os.path.join(plasmid_dir, file)

        try:
            df = pd.read_csv(filepath, sep='\t')
        except Exception as e:
            print(f'Error when reading in {file}: {e}')
            continue

        # extract batch_id
        match = re.search(r'(autumn|winter|spring|summer)_samples_\d+', file)
        if not match:
            print(f'No valid batch_id in {file}')
            continue

        batch_id = match.group()
        df['batch_id'] = batch_id

        # adjust column name for the following merge
        df.rename(columns={'sequence_id': 'contig_name'}, inplace=True)

        classification_by_batch[batch_id] = df[['contig_name', 'dmc_classification', 'general_classification']]

        # check basics
        print(f'{batch_id} – {df.shape[0]:,} entries')
        print('Plasmid head:', df.head(2))

    return classification_by_batch

 # load_taxonomy()
def load_taxonomy(tax_dir):
    '''
    # Function for reading in taxonomic information (lineage column) per contig ID
    # output: dictionary {batch_id: DataFrame} with taxonomic classification
    '''
    tax_dict = {}
    for file in os.listdir(tax_dir):
        if not file.endswith('.txt'):
            continue
        filepath = os.path.join(tax_dir, file)
        try:
            # read in df
            df = pd.read_csv(filepath, sep='\t', header=0)

            # Correct column name: '# contig' → 'Chr'
            df.columns = [col.strip() for col in df.columns]  # Leerzeichen entfernen
            if '# contig' in df.columns:
                df.rename(columns={'# contig': 'contig_name'}, inplace=True)
            elif 'contig' in df.columns:
                df.rename(columns={'contig': 'contig_name'}, inplace=True)

            # Check for 'contig_name' und 'lineage'
            if 'contig_name' not in df.columns or 'lineage' not in df.columns:
                print(f'{file} does not contain expected column name.')
                continue

            # extract batch id from file name
            match = re.search(r'(autumn|winter|spring|summer)_samples_\d+', file)
            if match:
                batch_id = match.group()
                df['batch_id'] = batch_id
                tax_dict[batch_id] = df[['contig_name', 'lineage']]

                # check basics
                print(f'{batch_id} – {df.shape[0]:,} entries')
                print('Taxonomy head:', df.head(2))
        except Exception as e:
            print(f'Error with {file}: {e}')


    return tax_dict

 # merge_counts_with_rgi()
def merge_counts_with_rgi(feature_counts_dict, rgi_dict, plasmids, taxonomy, out_dir):
    '''
   # Main function: merges feature counts with RGI for getting an ARG profile for each sample
   # for each batch:
    # filters for ARGs in feature counts: only keep RGI appearing genes
    # transforms to long format (one row = one sample-gene pair)
    # normalization: raw count / (length of gene / 1000) = CPK (counts per kilobase)
    # merges with RGI (ARO, Drug Class, ..)
    # shortens sample names (cut off ".bam")
    # generates gene-length-normalized abundance of each ARG per sample
    # generates relative abundance per sample: for each sample the number of normalized
        # ARGs is calculated; then each ARG abundance is divided through sample total ARG abundance
    # relative abundance per ARG = Share of the total ARG pool in sample
    '''
    for batch_id, fc_df in feature_counts_dict.items():
        if batch_id not in rgi_dict:
            print(f'No matching rgi file for {batch_id}, file skipped.')
            continue

        try:
            rgi_df = rgi_dict[batch_id]
            arg_geneids = rgi_df['Geneid_full'].unique()

            # keep only genes annotated as ARGs by RGI
            fc_subset = fc_df[fc_df['Geneid_full'].isin(arg_geneids)].copy()
            if fc_subset.empty:
                print(f'No overlapping genes in batch {batch_id}.')
                continue

            # extract sample columns
            sample_cols = [col for col in fc_subset.columns if col.startswith('Mapping/') and col.endswith('.bam')]

            # Long format: one row per gene-sample-combination
            melted = fc_subset.melt(
                id_vars=['Geneid_full', 'Length', 'contig_name'],
                value_vars=sample_cols,
                var_name='sample',
                value_name='raw_count'
            )

            # normalize by gene length (counts per kilobase = CPK)
            # raw counts/ (gene length in kb)
            melted['counts_normalized_gene_length'] = melted['raw_count'] / (melted['Length'] / 1000)

            # merge with RGI annotations
            merged = melted.merge(
                rgi_df[['Geneid_full', 'Best_Hit_ARO', 'Drug Class', 'Resistance Mechanism']],
                on='Geneid_full',
                how='inner'
            )

            # check if merge was successful
            print('Merged df:', merged.head(10))
            print('Merged df column names:', merged.columns)

            # add plasmid and taxonomy information
            merged_plasmid = merged.merge(
                plasmids[batch_id],
                on='contig_name',
                how='left'
            )
            merged_full = merged_plasmid.merge(
                taxonomy[batch_id],
                on='contig_name',
                how='left'
            )

            # check if merges with plasmid and taxonomic dfs were successful
            print('Merged df after adding plasmid and tax information:', merged_full.head(10))
            print('Merged df column names:', merged_full.columns)

            # shorten sample name (remove paths and .bam)
            merged_full['sample_short'] = merged_full['sample'].str.extract(r'([^/_]+)\.bam$')[0]

            # aggregation: aggregate at ARG level per sample
            # sums normalized abundance across all entries belonging to the same ARG
            arg_profile = (
                merged_full.groupby(['sample_short', 'Best_Hit_ARO', 'Drug Class', 'Resistance Mechanism', 'Geneid_full',
                                     'raw_count', 'lineage'])
                .agg(
                    counts_normalized_gene_length=('counts_normalized_gene_length', 'sum'),
                    contigs=('contig_name', lambda x: list(sorted(set(x))))  # list of contigs associated with resp. ARG
                )
                .reset_index()
            )


            # Another visual check
            print('ARG profile after aggregation:', arg_profile.head(5))
            
            # exclude ARGs with a normalized gene length count < 3
            arg_profile = arg_profile[arg_profile['counts_normalized_gene_length'] >= 3].copy()

            # calculate relative abundance per sample based on CPK-normalized values
            # This expresses each ARG as a fraction of the total ARG abundance in a sample
            arg_profile['relative_abundance'] = arg_profile.groupby('sample_short')['counts_normalized_gene_length'] \
                .transform(lambda x: x / x.sum())

            # Save results
            out_path = os.path.join(out_dir, f"{batch_id}_arg_profile_new_test.csv") ##TODO
            arg_profile.to_csv(out_path, index=False)
            print(f'ARG profile saved in saving path: {out_path}')

        except MemoryError:
            print(f'Memory error with {batch_id} - skip file')
            continue
        except Exception as e:
            print(f'Error with {batch_id}: {e}')
            continue


### Run the functions for reading in data
# Read in featureCounts
feature_counts = process_feature_counts(dir_in_feature_counts)
# Read in rgi annotations
rgi_outputs = load_rgi_outputs_clean(dir_in_rgi_output)
# Read in taxonomy and plasmid information
plasmids = load_plasmid(dir_in_plasmid_classification)
taxonomy = load_taxonomy(dir_in_taxonomy)
# Execute main function
merge_counts_with_rgi(feature_counts, rgi_outputs, plasmids, taxonomy, output_folder)
