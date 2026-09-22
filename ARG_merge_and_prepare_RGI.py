##############################################################################
### Script for merging and preparing ARG profiles per sample for exploring ###
##############################################################################

## This script:
    # reads in the ARG profiles per co-assembly batch (base_dir)
    # merges these profiles to one dataframe
    # adjust date columns for getting datetime objects
    # combines ARG profile with metadata
    # splits the "lineage" column into separated taxonomic unit columns
    # adds the relative abundance of each ARG in comparison to the full gene pool (gene_dir)

## Import packages
import pandas as pd
import os
from glob import glob
import numpy as np
pd.set_option('display.max_columns', None)
pd.set_option('display.max_rows', None)

## Define data directory and output folder paths
base_dir = 'Data/ARG_profiles/'
metadata = 'Data/Metadata/combined_clean_data_no1.csv'
gene_dir = 'Data/gene_quantification'

## Define functions
 # load_and_concat_csvs()
def load_and_concat_csvs(season, directory, loc):
    '''
    # reads in csv in base_dir based on file name pattern
    # concatenates all csv files to one dataframe
    '''
    pattern = os.path.join(
        directory,
        f'{season}_samples_{loc}_arg_profile_new_test.csv'
    )
    files = glob(pattern)

    dfs = []
    for file in files:
        try:
            df = pd.read_csv(file)
            df['season'] = season
            df['location'] = loc
            dfs.append(df)
        except Exception as e:
            print(f'Error with {file}: {e}')

    return pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame()

 # split_lineage()
def split_lineage(lineage_string):
    '''
    # splits taxonomic column "lineage" into separated columns
    # returns None as column entry when a taxonomic level has NA
    '''
    if pd.isna(lineage_string):
        return [None]*7

    parts = lineage_string.split(';')
    clean = []

    for part in parts:
        if '__' in part:
            clean.append(part.split('__')[1])
        else:
            clean.append(None)

    # fill up to 7 levels
    clean += [None] * (7 - len(clean))

    return clean[:7]

## Execute functions
# before, define location and season variable lists
locations = [4,6,7,8,9,10,11,13,14,15]
seasons = ['autumn', 'winter', 'spring', 'summer']

# create empty list
all_dfs = []

# run function per season and location and append each generated dataframe to all_dfs
for season in seasons:
    for loc in locations:
        df_temp = load_and_concat_csvs(season, base_dir, loc)
        if not df_temp.empty:
            all_dfs.append(df_temp)

# final combined dataframe
all_seasons_df = pd.concat(all_dfs, ignore_index=True)

# check up
print('This is the final ARG profile data frame:', all_seasons_df.head(10))
print('ARG profile columns:', all_seasons_df.columns)
print('ARG profile shape:', all_seasons_df.shape)

## Data adjustments and preparation for visualizing
# extract location, weekday letter, week number and year using regular expressions
pattern = r'^s(\d{1,2})([A-Za-z])(\d{1,2})(\d{2})$'
all_seasons_df[['location', 'weekday_letter', 'week', 'year']] = \
     all_seasons_df['sample_short'].str.extract(pattern)
# converting data type in date columns and creating an actual datetime object
all_seasons_df['week'] = all_seasons_df['week'].astype(int)
all_seasons_df['year'] = all_seasons_df['year'].astype(int) + 2000

all_seasons_df['week_start'] = pd.to_datetime(all_seasons_df['year'].astype(str) + all_seasons_df['week'].astype(str) + '1',
                                               format='%Y%W%w', errors='coerce')
# extract month
all_seasons_df['month'] = all_seasons_df['week_start'].dt.month
all_seasons_df['month_name'] = all_seasons_df['week_start'].dt.month_name()
all_seasons_df['month_year'] = all_seasons_df['year'].astype(str) + '-' + all_seasons_df['month'].astype(str).str.zfill(2)

# also generate year_week column in case this is easier for visualizing
all_seasons_df['year_week'] = all_seasons_df['year'].astype(str) + '-' + all_seasons_df['week'].astype(str).str.zfill(2)

# merge metadata with all_seasons_df based on sample column
meta_df = pd.read_csv(metadata, header=0, index_col=0, sep=',')
meta_df = meta_df.rename(columns={'sample': 'sample_short'})
all_seasons_df = all_seasons_df.merge(
    meta_df,
    how='left',
    left_on='sample_short',
    right_index=True
)

# add habitat type
all_seasons_df['location'] = all_seasons_df['location'].astype(int)

conditions = [
    all_seasons_df['location'] == 8,
    all_seasons_df['location'].isin([4, 6, 7]),
    all_seasons_df['location'].isin([9, 10, 11, 13, 14, 15])
]
choices = ['Freshwater', 'Coast', 'Estuary']

all_seasons_df['habitat_type'] = np.select(conditions, choices, default='Unknown')


## Split "lineage" column into separated taxonomic units
tax_levels = ['domain1','domain', 'phylum', 'class', 'order', 'family', 'genus']

all_seasons_df[tax_levels] = (
    all_seasons_df['lineage']
    .apply(split_lineage)
    .apply(pd.Series)
)

## Calculate for each ARG the relative abundance in relation to the whole gene pool
# read in files
files = glob(os.path.join(gene_dir, '*counts*.txt'))

all_gene_totals = []

for f in files:
    # print check
    print('This is file:', f)

    # read in featureCounts file (jumping over meta line starting with "#")
    df = pd.read_csv(f, sep='\t', comment='#')

    # extract sample columns (all column after "Length" column)
    sample_cols = df.columns[6:]

    # extract basename
    clean_names = pd.Series(sample_cols).apply(lambda x: os.path.basename(x))

    # remove ".bam"
    clean_names = clean_names.str.replace('.bam', '', regex=False)

    # extract sample ID out of basename
    clean_names = clean_names.str.extract(r'(s\d+[MT]\d{2}\d{2})')[0]

    # prepare dictionary with clean sample IDs
    rename_map = dict(zip(sample_cols, clean_names))

    # normalize all gene entries in feature counts with their gene length
    # before: calculate kilobase length (/ 1000)
    length_kb = df['Length'] / 1000
    rpk_df = df[sample_cols].div(length_kb, axis=0).rename(columns=rename_map)

    # sum up the normalized gene counts per sample
    sample_sums = rpk_df.sum(axis=0)

    # create a temporary dataframe (one row = one sample)
    tmp = pd.DataFrame({
        'sample_short': sample_sums.index,
        'total_gene_pool_RPK': sample_sums.values
    })
    all_gene_totals.append(tmp)

# combine all tmp dataframes to one
concat_df = pd.concat(all_gene_totals, ignore_index=True)

# merging whole genome dataset with normalized gene pools per sample with ARG data set
merged_df = all_seasons_df.merge(
    concat_df,
    on='sample_short',
    how='left'
)

# calculate relative abundance in relation to the whole gene pool
merged_df['ARG_relative_abundance_total_gene_pool'] = (
    merged_df['counts_normalized_gene_length'] / merged_df['total_gene_pool_RPK']
)

# print check
print(merged_df.head(5))

# save final dataframe
merged_df.to_csv("output_ARG_profile_final.csv",
                sep=",", header=True)