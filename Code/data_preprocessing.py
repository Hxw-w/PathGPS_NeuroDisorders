
#%%
import pandas as pd
import os
import numpy as np

#%%
# Load all Excel files we want
file_list = [
    "adhd2022.xlsx", "adrd2022.xlsx", "als2021.xlsx", 
    "alz2019.xlsx", "ea2022.xlsx", "mdd2025.xlsx", "neuro2018.xlsx", 
    "ptsd2024.xlsx", "scz2022.xlsx", "bip2024.xlsx", "panic2019.xlsx",
    "asd2019.xlsx", "an2017.xlsx", "ocs2024.xlsx", "ocd2024.xlsx"
]

#%%
# Define the order of columns
column_order = ["CHR", "BP", "SNP", "BETA", "SE", "P"]
all_disorder_files = {}

for file in file_list:
    # Use file name (without extension) as the key
    df_name = os.path.splitext(os.path.basename(file))[0]
    # Load the Excel file from folder original_data
    df = pd.read_excel(os.path.join("original_data", file))
    
    # Hardcode ptsd2024 case
    if df_name == "ptsd2024":
        # Calculate SE and BETA 
        if set(["FREQ", "NEFF", "Z"]).issubset(df.columns):
            df["SE"] = 1 / np.sqrt(df["NEFF"] * 2 * df["FREQ"] * (1 - df["FREQ"]))
            df["BETA"] = df["Z"] * df["SE"]      
        # Only keep CHR, BP, SNP, BETA, SE, P 
        cols_present = [col for col in column_order if col in df.columns]
        df = df[cols_present]
    else:
        # Map OR to BETA if needed
        if "OR" in df.columns and "BETA" not in df.columns:
            df["BETA"] = np.log(df["OR"])
        # Drop the OR column if it exists
        if "OR" in df.columns:
            df = df.drop(columns=["OR"])
        # Reorder columns if possible (keep only columns that exist)
        cols_present = [col for col in column_order if col in df.columns]
        df = df[cols_present + [col for col in df.columns if col not in cols_present]]
    
    # Store in dictionary
    all_disorder_files[df_name] = df

    # Print first 5 rows
    print(f"First 5 rows of {df_name}:")
    print(df.head(), "\n")

#%%
# Save the dictionary all_disorder_files to a file
import pickle
with open("all_disorders.pkl", "wb") as f:
    pickle.dump(all_disorder_files, f)       

#%%
import pickle
with open("all_disorders.pkl", "rb") as f:
    all_disorder_files = pickle.load(f)

#%%
#################################################
# Add negative control traits hair_color.xlsx
import pysam

# Open the bgzip file
with pysam.BGZFile("variants.tsv.bgz", "r") as f:
    variants = pd.read_csv(f, sep="\t", compression="infer", usecols=["variant", "chr", "pos", "rsid"])

#%%
variants = variants.rename(columns={"chr": "CHR", "pos": "BP", "rsid": "SNP"})

#%%
# Add extra traits hair_color.xlsx
# load hair_color.xlsx to hair_color_df
hair_color_df = pd.read_excel('hair_color.xlsx')

#%%
# left join hair_color_df with variants on 'variant'
hair_color = pd.merge(variants, hair_color_df, how="left", on="variant")
# drop the 'variant' column
hair_color = hair_color.drop(columns=["variant"])

#%%
# Add hair_color to all_disorder_files
all_disorder_files["hair_color"] = hair_color
#################################################

#%%
import re

#%%
def clean_snp(snp):
    """Extract rs number as string if SNP starts with 'rs', else None."""
    if isinstance(snp, str) and snp.startswith("rs"):
        # Get digits after 'rs', stop at first '_' to avoid artificially added suffixes
        match = re.match(r"rs(\d+)", snp)
        if match:
            return match.group(1)
    return None

def add_snp_rs(df):
    """Add rs number to a separate column SNP_rs."""
    df["SNP_rs"] = df["SNP"].apply(clean_snp) if "SNP" in df.columns else None 
    return df

#%%
all_disorder_files = {name: add_snp_rs(df) for name, df in all_disorder_files.items()}

#%%
# For alz2019, remove all CHR that is not int
all_disorder_files["alz2019"] = all_disorder_files["alz2019"][all_disorder_files["alz2019"]["CHR"].apply(lambda x: isinstance(x, int))]

# for all traits, remove CHR that is not int
for name, df in all_disorder_files.items():
    all_disorder_files[name] = df[df["CHR"].apply(lambda x: isinstance(x, int))]

#%%
# Find all unique CHR+BP+SNP combinations across all dataframes
def find_unique_chr_bp_snp(all_dfs):
    unique_chr_bp_snp = set()
    for df in all_dfs.values():
        if "CHR" in df.columns and "BP" in df.columns and "SNP_rs" in df.columns:
            unique_chr_bp_snp.update(zip(df["CHR"], df["BP"], df["SNP_rs"]))
    return unique_chr_bp_snp
chr_bp_snp_set = find_unique_chr_bp_snp(all_disorder_files)
# Print number of unique CHR+BP+SNP combinations
print(f"Number of unique CHR+BP+SNP combinations across all disorders: {len(chr_bp_snp_set)}")


#%%
# Make a dataframe with Sorted (CHR, BP, SNP) Skeleton
# transfer "X" and "Y" to 23 and 24
chr_bp_snp_set = {(chr_ if chr_ not in ["X", "Y"] else 23 if chr_ == "X" else 24, bp, snp) for chr_, bp, snp in chr_bp_snp_set}
# make sure all values in CHR are integers and BP are integers
chr_bp_snp_set = {(int(chr_), int(bp), snp) for chr_, bp, snp in chr_bp_snp_set if isinstance(chr_, (int, str)) and isinstance(bp, (int, str))} 

# Convert the set to a list for sorting
chr_bp_snp_list = list(chr_bp_snp_set)

# Sort by CHR (int), then BP (int)
chr_bp_snp_list.sort(key=lambda x: (int(x[0]), int(x[1])))

# Make initial DataFrame with SNP_rs
merged_df_snp = pd.DataFrame(chr_bp_snp_list, columns=["CHR", "BP", "SNP_rs"])

#%%
# Iteratively Add Columns for Each Dataset
for df_name, df in all_disorder_files.items():
    
    # 1. Prepare current df: SNP_rs and no SNP_rs subsets
    df_rs = df[df["SNP_rs"].notna()].copy()
    df_rs["SNP_rs"] = df_rs["SNP_rs"].astype(int)
    cols_to_use_rs = ['CHR', 'BP', 'SNP_rs']
    for col in ['BETA', 'SE', 'P']:
        if col in df.columns:
            cols_to_use_rs.append(col)
    rename_dict = {c: f"{c}_{df_name}" for c in ['BETA', 'SE', 'P'] if c in df.columns}
    df_rs = df_rs[cols_to_use_rs].rename(columns=rename_dict)

    df_no_rs = df[df["SNP_rs"].isna()].copy()
    cols_to_use_no_rs = ['CHR', 'BP']
    for col in ['BETA', 'SE', 'P']:
        if col in df.columns:
            cols_to_use_no_rs.append(col)
    df_no_rs = df_no_rs[cols_to_use_no_rs].rename(columns=rename_dict)
    
    # 2. Split skeleton master: with and without SNP_rs
    merged_df_snp_rs = merged_df_snp[merged_df_snp["SNP_rs"].notna()].copy()
    merged_df_snp_rs["SNP_rs"] = merged_df_snp_rs["SNP_rs"].astype(int)
    merged_df_snp_no_rs = merged_df_snp[merged_df_snp["SNP_rs"].isna()].copy()

    # 3. Merge each part
    if not merged_df_snp_rs.empty and not df_rs.empty:
        merged_df_snp_rs = pd.merge(
            merged_df_snp_rs, df_rs,
            how='left', on=['CHR', 'BP', 'SNP_rs']
        )
    if not merged_df_snp_no_rs.empty and not df_no_rs.empty:
        merged_df_snp_no_rs = pd.merge(
            merged_df_snp_no_rs, df_no_rs,
            how='left', on=['CHR', 'BP']
        )

    # 4. Concat both result parts (order is preserved, if index is not changed)
    merged_df_snp = pd.concat([merged_df_snp_rs, merged_df_snp_no_rs], ignore_index=True)

    print(f"Added columns for {df_name}, current shape: {merged_df_snp.shape}")

#%%
# Add SNP column before SNP_rs
def add_snp_column(df):
    # Create SNP column from SNP_rs
    df["SNP"] = df["SNP_rs"].apply(lambda x: f"rs{x}" if pd.notna(x) else None)
    # Remove the .0 from teh end of SNP values
    df["SNP"] = df["SNP"].astype(str).str.replace(".0", "", regex=False)
    # Reorder columns to have SNP before SNP_rs
    cols = list(df.columns)
    if "SNP" in cols and "SNP_rs" in cols:
        snp_index = cols.index("SNP")
        snp_rs_index = cols.index("SNP_rs")
        if snp_index > snp_rs_index:
            # Move SNP before SNP_rs
            cols.insert(snp_rs_index, cols.pop(snp_index))
    df = df[cols]
    return df
merged_df_snp = add_snp_column(merged_df_snp)

#%%
# save to parquet
merged_df_snp.to_parquet("merged_data.parquet", index=False)

#%%
# Load merged_df_snp from parquet
merged_df_snp = pd.read_parquet("merged_data.parquet")

#%%
# Drop chr 23 
merged_df_snp = merged_df_snp[merged_df_snp["CHR"] != 23]
# print the shape of the dataframe
print(f"Shape of merged_df_snp after dropping chr 23: {merged_df_snp.shape}")

#%%
p_cols = [col for col in merged_df_snp.columns if col.startswith("P_")]
# We have 14 traits, the NA ratio for each p_ column
na_ratios = merged_df_snp[p_cols].isna().mean()
print(na_ratios)

# Get the 10% quantile for each P_ column, (set this as an adjustable threshold in the package)
quantiles_10 = merged_df_snp[p_cols].quantile(0.1)
print(quantiles_10)

# Drop rows where all p_ are > 10%
selected_df = merged_df_snp[~merged_df_snp[p_cols].gt(quantiles_10).all(axis=1)]

#%%
# Save selected_df to parquet
selected_df.to_parquet("selected_disorder_data.parquet", index=False)

#%%
# Load selected_df from parquet
selected_df = pd.read_parquet("selected_disorder_data.parquet")

#%%
# Separate rows with less than 8 missing P_ and >= 8 missing P_ columns (set as an adjustable threshold in the package)
selected_p_cols = [col for col in selected_df.columns if col.startswith("P_")]
selected_beta_cols = [col.replace("P_", "BETA_") for col in selected_p_cols]
selected_se_cols = [col.replace("P_", "SE_") for col in selected_p_cols]
selected_cols = ["CHR", "BP", "SNP"] + selected_p_cols + selected_beta_cols + selected_se_cols
selected_df_light_missing = selected_df[selected_df[selected_p_cols].isna().sum(axis=1) < 8].copy() # manually change to 9 if added hair color
selected_df_heavy_missing = selected_df[~selected_df.index.isin(selected_df_light_missing.index)].copy()

#%%
# Print unique CHR values in selected_df_light_missing
unique_chr_light_missing = selected_df_light_missing["CHR"].unique()
print(f"Unique CHR values in selected_df_light_missing: {unique_chr_light_missing}")

#%%
# Set the get snp process into a function, so that every time we need to put SNPs into PLINK, we can just call this function
def get_snps(df):
    """Extract SNP column from the DataFrame and clean it."""
    snps = df[["SNP"]].copy()
    # remove na values and header rows
    snps = snps[snps["SNP"].notna() & (snps["SNP"] != "SNP")]
    # reset index
    snps.reset_index(drop=True, inplace=True)
    # remove .0 from the end of SNP values
    # snps["SNP"] = snps["SNP"].astype(str).str.replace(".0", "", regex=False)
    return snps

#%%
# get snp from selected_df_heavy_missing
mysnps_missing = get_snps(selected_df_heavy_missing)

# save mysnps_missing to txt files, the file will be used for PLINK to pruned and get independent SNPs
mysnps_missing.to_csv("mysnps_missing.txt", index=False, header=False)
#%%
# Load pruned SNPs
pruned_missing = set(x.strip() for x in open("data_maf0.01_rs_ref/pruned_snps_missing.prune.in"))
# Convert pruned from set to list
pruned_list = list(pruned_missing)
# Filter merged_df_snp using pruned list
pruned_missing_df = selected_df[selected_df["SNP"].isin(pruned_list)].copy()

#%%
# For CHR=4, 5, 10, 13, 18, 19 keep 100 rows with least number of NaN values in P_ columns, save to a new dataframe: additional rows
# chr_to_keep = chr 1-22 except in unique_chr_light_missing
chr_to_keep = [chr_ for chr_ in range(1, 23) if chr_ not in unique_chr_light_missing]
chr_to_keep = [4, 5, 10, 13, 18, 19]
additional_rows = pd.DataFrame(columns=selected_cols)
for chr_ in chr_to_keep:
    # Filter rows for the current CHR
    chr_rows = pruned_missing_df[pruned_missing_df['CHR'] == chr_]
    # Count NaN values in P_ columns
    p_nan_counts = chr_rows[selected_p_cols].isna().sum(axis=1)
    # Sort by number of NaN values and keep the first 100 rows
    selected_rows = chr_rows.loc[p_nan_counts.nsmallest(100).index]
    # Append to additional_rows
    additional_rows = pd.concat([additional_rows, selected_rows], ignore_index=True)

#%% 
# Concat additional_rows to selected_df_light_missing
selected_df_light_missing = pd.concat([selected_df_light_missing, additional_rows], ignore_index=True)
# Reset index
selected_df_light_missing.reset_index(drop=True, inplace=True)
# Remove additional_rows from pruned_missing_df
pruned_missing_df = pruned_missing_df[~pruned_missing_df.index.isin(additional_rows.index)].copy()
# Reset index
pruned_missing_df.reset_index(drop=True, inplace=True)

#%%
mysnps_light_missing = get_snps(selected_df_light_missing)
mysnps_heavy_missing = get_snps(pruned_missing_df)
mysnps_filt = pd.concat([mysnps_light_missing, mysnps_heavy_missing], ignore_index=True)

#%%
# Save as mysnps.txt, the file will be used for PLINK to get close LD pairs
mysnps_filt.to_csv("mysnps_filt.txt", index=False, header=False)

#%%
# Load LD pairs (only keep r2 above a threshold)
ld = pd.read_csv('data_maf0.01_rs_ref/ld_pairs.ld', delim_whitespace=True)

#%% 
# For SNP_A and SNP_B, filter the pairs that SNP_A in mysnps_light_missing and SNP_B in mysnps_heavy_missing or vice versa
mysnps_light_missing = mysnps_light_missing['SNP'].tolist()
mysnps_heavy_missing = mysnps_heavy_missing['SNP'].tolist()

#%%
ld_pairs = ld[
    (ld['SNP_A'].isin(mysnps_light_missing) & ld['SNP_B'].isin(mysnps_heavy_missing)) |
    (ld['SNP_B'].isin(mysnps_light_missing) & ld['SNP_A'].isin(mysnps_heavy_missing))
].copy()

# For consistency, always treat the light-missing as SNP_A and heavy-missing as SNP_B
ld_pairs['target'] = np.where(ld_pairs['SNP_A'].isin(mysnps_light_missing), ld_pairs['SNP_A'], ld_pairs['SNP_B']) 
ld_pairs['donor']  = np.where(ld_pairs['SNP_A'].isin(mysnps_heavy_missing), ld_pairs['SNP_A'], ld_pairs['SNP_B'])

# Sort by R2 descending (best LD partners first)
ld_pairs = ld_pairs.sort_values(['target', 'R2'], ascending=[True, False])

# Only keep that columns R2, target, donor
ld_pairs = ld_pairs[['R2', 'target', 'donor']].reset_index(drop=True)

#%%
# Print the shape of the ld_pairs dataframe
print(f"Shape of ld_pairs: {ld_pairs.shape}")
# number of unique records in 'target'
print(f"Number of unique records in 'target': {ld_pairs['target'].nunique()}")
# number of unique records in 'donor'
print(f"Number of unique records in 'donor': {ld_pairs['donor'].nunique()}")

#%%
# Create imputed_df and pruned_missing_df_impute to do imputation
# imputed_df is the target of imputation, it will be filled with values from pruned_missing_df_impute
imputed_df = selected_df_light_missing.copy()
pruned_missing_df_impute = pruned_missing_df.copy()

#%%
# merge ld_pairs to imputed_df using 'target'and 'SNP', keep all rows in imputed_df
imputed_df = pd.merge(imputed_df, ld_pairs, left_on='SNP', right_on='target', how='left')
# merge pruned_missing_df to imputed_df using 'donor' and 'SNP', keep all rows in imputed_df
imputed_df = pd.merge(imputed_df, pruned_missing_df_impute, left_on='donor', right_on='SNP', how='left', suffixes=('', '_donor'))

#%%
# For each donor SNP (may appear multiple times as “donor”),
# For each column, only use this donor to impute the first encountered NaN in the target,
# Ignore subsequent NaNs for that column/target from this donor.
# Steps: 1. Sort so the “first” for each donor/column is clear (optional: add sort by R2 if needed).
# 2. For each column, find, per donor, the first row where the target needs imputation.
# 3. Only impute that first occurrence for each donor/column.

for col in selected_cols:
    donor_col = col + '_donor'
    if donor_col in imputed_df.columns:
        # Find where imputation is possible (target is NA, donor is not)
        need_impute = imputed_df[col].isna() & imputed_df[donor_col].notna()

        # For each donor SNP, only keep the first occurrence (per column)
        # (donor SNP is in 'donor' column, target is in 'SNP')
        mask = pd.Series(False, index=imputed_df.index)

        # Group by donor SNP
        for donor, group in imputed_df[need_impute].groupby(imputed_df['donor']):
            if not group.empty:
                # Only use the first row index for this donor and column
                first_idx = group.index[0]
                mask[first_idx] = True

        # Only impute in the marked first rows
        imputed_df.loc[mask, col] = imputed_df.loc[mask, donor_col]

        # Drop the donor column as before
        imputed_df = imputed_df.drop(columns=[donor_col])


#%%
# Get all duplicated chr-bp-snp combinations in imputed_df
duplicated_rows = imputed_df[imputed_df.duplicated(subset=["CHR", "BP", "SNP"], keep=False)]
# Get first non-NaN per column
dedup_df = duplicated_rows.groupby(['CHR', 'BP', 'SNP'], as_index=False).agg(lambda x: x.dropna().iloc[0] if x.notna().any() else np.nan)
# Remove rows with combinations in duplicated_rows from imputed_df
imputed_df_nodup = imputed_df[~imputed_df.set_index(['CHR', 'BP', 'SNP']).index.isin(duplicated_rows.set_index(['CHR', 'BP', 'SNP']).index)]
# concatenate dedup_df with imputed_df_nodup
imputed_df = pd.concat([imputed_df_nodup, dedup_df], ignore_index=True)


#%%
#keep selected columns
imputed_df = imputed_df[selected_cols]  
# Reset index
imputed_df.reset_index(drop=True, inplace=True)

print("NaN percentage in each traits after filling:")
print((imputed_df[selected_p_cols].isna().sum() / len(imputed_df)) * 100)

#%%
# Save imputed_df to parquet
imputed_df.to_parquet("imputed_disorder_data.parquet", index=False)

#%%
# Load imputed_df from parquet
imputed_df = pd.read_parquet("imputed_disorder_data.parquet")

selected_p_cols = [col for col in imputed_df.columns if col.startswith("P_")]

#%%
mysnps_imputed = get_snps(imputed_df)
# Save mysnps_imputed to txt file for the final PLINK independent filtering
mysnps_imputed.to_csv("mysnps_imputed.txt", index=False, header=False)

#%%
# Load pruned_snps_imputed
pruned_imputed = set(x.strip() for x in open("data_maf0.01_rs_ref/pruned_snps_imputed.prune.in"))
# Convert pruned_imputed from set to list
pruned_imputed_list = list(pruned_imputed)
# Filter imputed_df using pruned_imputed_list
pruned_imputed_df = imputed_df[imputed_df["SNP"].isin(pruned_imputed_list)].copy()
# print percentage of NaN values in each column after filtering
print("NaN percentage in each traits after filtering:")
print((pruned_imputed_df[selected_p_cols].isna().sum() / len(pruned_imputed_df)) * 100)
# print all unique CHR values in pruned_imputed_df
unique_chr_imputed = pruned_imputed_df["CHR"].unique()

#%%
# for each chr, drop rows with more than 3 NaN values in P_ columns, drop one by one till less than 10 rows left then stop
def drop_rows_by_chr(df, chr_col='CHR', p_cols=None, max_nan=3, min_rows=10):
    """Drop rows by CHR, keeping at least min_rows with less than max_nan NaN in p_cols."""
    if p_cols is None:
        p_cols = [col for col in df.columns if col.startswith("P_")]
    
    # Create a copy to avoid modifying the original DataFrame
    df_copy = df.copy()
    
    # Iterate over unique CHR values
    for chr_value in df_copy[chr_col].unique():
        chr_df = df_copy[df_copy[chr_col] == chr_value]
        while chr_df[p_cols].isna().sum(axis=1).gt(max_nan).any() and len(chr_df) > min_rows:
            # Drop the row with the most NaN values
            row_to_drop = chr_df[p_cols].isna().sum(axis=1).idxmax()
            df_copy.drop(index=row_to_drop, inplace=True)
            chr_df = df_copy[df_copy[chr_col] == chr_value]
    
    return df_copy
# Apply the function to pruned_imputed_df
final_df = drop_rows_by_chr(pruned_imputed_df, p_cols=selected_p_cols, max_nan=3, min_rows=10)

# print the number of records under each unique CHR value in final_df
print("Number of records under each unique CHR value in final_df:")
print(final_df['CHR'].value_counts())
# print percentage of NaN values in each column after filtering
print("NaN percentage in each traits after filtering:")
print((final_df[selected_p_cols].isna().sum() / len(final_df)) * 100)

#%%
# Save final_df to parquet
final_df.to_parquet("final_data.parquet", index=False)

#%%
# Save to csv
final_df.to_csv("final_data.csv", index=False)
