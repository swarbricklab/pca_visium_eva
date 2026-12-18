#!/usr/bin/env python3

# --- Aim
# Import visium data into anndata object & and do some basic qc
# Save results as .h5ad file

# NOTA BENE !!!
# adata.uns['metadata']['sample_id'] contains section level sample_id. Relevant in cases where two different sample ids are on a single slide (e.g., 'P10-1_P3-1')
# adata.obs['sample_id'] contains barcode level sample_id. As above - spots are assigned to samples manually in Loupe (e.g., 'P10-1' and 'P3-1'; spots not assigned to either sample are 'Exclude')

# --- Define environment
# env: preprocessing

# --- Load packages
import argparse
import scanpy as sc
import pandas as pd
import anndata as ad

import numpy as np
import os

import matplotlib.pyplot as plt


sc.settings.verbosity = 3

# --- Argparse arguments

parser = argparse.ArgumentParser(description="Import Visium data & save as .h5ad file",
                              formatter_class=argparse.ArgumentDefaultsHelpFormatter)

# Required
parser.add_argument("--project_dir", help="Path to the root of the project directory")
parser.add_argument("--raw_data_dir", help="Path to raw data")
parser.add_argument("--h5ad_dir", help="Path to directory for .h5ad output files")
parser.add_argument("--spot_anno_dir", help="Path to directory for per-spot annotations (from Loupe)")
parser.add_argument("--section_name", help="Section name")
parser.add_argument("--min_count", help="Minimal number of counts per spot", type=int)
parser.add_argument("--min_gene", help="Minimal number of genes per spot", type=int)
#parser.add_argument("--outs_path", help="Path to spaceranger 'outs'")
parser.add_argument("--use_data", help="Which data to use (log_norm or SCT)")


args = vars(parser.parse_args())


# --- Arguments
project_dir=args["project_dir"]
raw_data_dir = args["raw_data_dir"]
h5ad_dir=args["h5ad_dir"]
spot_anno_dir=args["spot_anno_dir"]

section_name=args["section_name"]
min_count=args["min_count"]
min_gene=args["min_gene"]
# min_spots=args["min_spots"]
use_data=args["use_data"]

# --- Arguments

# project_dir = "/share/ScratchGeneral/evaapo/projects/PCa_Visium/pca_visium_eva"
# data_dir = os.path.join(project_dir, 'data')
# res_dir = os.path.join(project_dir, "results")
# raw_data_dir=os.path.join(project_dir, 'data', 'processed', 'spaceranger_outs')
# h5ad_dir = os.path.join(project_dir, 'data', 'processed', 'anndata_objects')
# spot_anno_dir = os.path.join(project_dir, 'data', 'spot_annotation')

# Print the arguments
print(f'Raw data dir: {raw_data_dir}')
print(f'.h5ad dir: {h5ad_dir}')
print(f'Spot anno dir: {spot_anno_dir}')

print(f'Section name: {section_name}')
print(f'Min count: {min_count}')
print(f'Min gene: {min_gene}')
# print(f'Min spot: {min_spot}')
print(f'Use data: {use_data}')

# Make directories if they don't exist yet
# os.makedirs(h5ad_dir, exist_ok=True)

# --- Specify the path to spaceranger outs

outs_path = os.path.join(raw_data_dir, section_name, 'outs')

# -- Load data

# outs_path is a DVC import: never write into it (that changes the import's hash, which then cannot be
# pushed). scanpy >= 1.10 reads both 'spatial/tissue_positions.csv' (spaceranger >= 2.0) and the older
# 'spatial/tissue_positions_list.csv', so no conversion is needed.

adata = sc.read_visium(
    path=outs_path,
    source_image_path=os.path.join(outs_path, 'spatial'),
    library_id=section_name
)

adata.var_names_make_unique()


# --- Extract some info from the sample sheet

# Extract the section_id
sample_dir = os.path.join(project_dir, 'config')
sample_sheet_file = '20240716_sample_sheet.csv'

sample_sheet = pd.read_csv(os.path.join(sample_dir, sample_sheet_file))

sample_name = sample_sheet[sample_sheet['section_name'] == section_name]['sample_name'].values[0]
sample_id_uns = sample_sheet[sample_sheet['section_name'] == section_name]['sample_id_uns'].values[0]

# Create dictionary to store metadata
metadata_dict = {}

# sample name
metadata_dict['sample_name'] = sample_name
# sample id (at section level)
metadata_dict['sample_id'] = sample_id_uns
# patient id
metadata_dict['patient_id'] = sample_sheet[sample_sheet['sample_id_uns'] == sample_id_uns]['patient_id'].values[0]#.astype(str)
# visium slide id
metadata_dict['visium_slide_id'] = sample_sheet[sample_sheet['sample_name'] == sample_name]['visium_slide_id'].values[0]
# area
metadata_dict['area'] = sample_sheet[sample_sheet['sample_name'] == sample_name]['location_on_slide'].values[0]
# sample type
metadata_dict['sample_type'] = sample_sheet[sample_sheet['sample_name'] == sample_name]['type'].values[0]

# Add the metadata to the anndata object for convenience
adata.uns['metadata'] = metadata_dict
# to access this:
# adata.uns['metadata']['sample_id']

# Add in per-spot level sample-id (relevant when there are two samples on the same section) as meta data in adata.obs
files_in_dir = os.listdir(spot_anno_dir)

# Spot annotations are named '<section_name>_sample_id.csv'. Match exactly: a substring match can pick the
# wrong file with short de-identified names (e.g. 'A1_P2' would match 'A1_P25_...').
selected_file = None
expected_file = f"{section_name}_sample_id.csv"
if expected_file in files_in_dir:
    selected_file = os.path.join(spot_anno_dir, expected_file)

# Check if a file was found
if selected_file:
    # Read the selected file into a DataFrame
    try:
        df = pd.read_csv(selected_file, index_col='Barcode')  # Adjust options if it's not a CSV file
        print(f"Successfully read in: {selected_file}")
        print(df.head())  # Output the first few rows of the DataFrame
        # Add DataFrame to metadata as per-spot metadata in adata.obs
        for col in df.columns:
            adata.obs[col] = df[col]
    except Exception as e:
        print(f"Error reading file: {selected_file}. Exception: {e}")
else:
    print(f"Warning: No file containing '{section_name}' found in {spot_anno_dir}. Adding {sample_id_uns} to adata.obs.")
    adata.obs['sample_id'] = sample_id_uns


# --- Initial QC - done at section level

# Annotate the group of mitochondrial genes as 'mt'
adata.var['mt'] = adata.var_names.str.startswith(('MT-'))
print(f"Sample {sample_id_uns}: Mitochondrial genes:", adata.var['mt'].sum())

# Annotate hemoglobin genes as hb
adata.var['hb'] = adata.var_names.str.contains(("^HB[AB]"))
print(f"Sample {sample_id_uns}: Hemoglobin genes:", adata.var['hb'].sum())

# There are no ribosomal genes in the probe set
sc.pp.calculate_qc_metrics(
    adata, qc_vars=['mt','hb'], 
    percent_top=None, log1p=False, inplace=True)


# --- Flag spots with low QC values (but don't filter)
adata.obs['low_qc'] = np.where((adata.obs['total_counts'] <= min_count) | (adata.obs['n_genes_by_counts'] <= min_gene), 'low counts/genes', 'pass')

# Need to do this to make sure the pass isn't colored red if there is none below pass
adata.obs['low_qc'] = pd.Categorical(adata.obs['low_qc'], categories=['pass', 'low counts/genes'], ordered=True)

# Flag spots with low counts
adata.obs['low_counts'] = np.where(adata.obs['total_counts'] <= min_count, 'low_counts', 'pass')
adata.obs['low_counts'] = pd.Categorical(adata.obs['low_counts'], categories=['pass', 'low_counts'], ordered=True)

# Flag spots with low genes
adata.obs['low_gene'] = np.where(adata.obs['n_genes_by_counts'] <= min_gene, 'low_gene', 'pass')
adata.obs['low_gene'] = pd.Categorical(adata.obs['low_gene'], categories=['pass', 'low_gene'], ordered=True)

# Flag spots with 0 counts
adata.obs['no_counts'] = np.where(adata.obs.total_counts == 0.0, 'no counts', 'pass')
adata.obs['no_counts'] = pd.Categorical(adata.obs['total_counts'], categories=['pass', 'no counts'], ordered=True)


# --- Save output

outs_dir = os.path.join(h5ad_dir, 'raw')

os.makedirs(outs_dir, exist_ok=True)

print(f"Saving .h5ad files to {outs_dir}")

ad.AnnData.write(adata, filename=os.path.join(outs_dir, f"{section_name}_raw.h5ad"))


# --- Also make an object from the raw feature bc matrix
# Has spots that were detected to not be 'on tissue'
# Good to check for diffusion (counts in these spots should be low)

adata = sc.read_visium(
    path=outs_path,
    count_file='raw_feature_bc_matrix.h5',
    source_image_path=os.path.join(outs_path, 'spatial'),
    library_id=section_name
)

adata.var_names_make_unique()

# Calculate qc metrics
sc.pp.calculate_qc_metrics(adata, percent_top=None, log1p=False, inplace=True)


# --- Save output

os.makedirs(os.path.join(h5ad_dir, "raw_feature_bc_matrix"), exist_ok=True)
print(f"Saving .h5ad files to {h5ad_dir}")

ad.AnnData.write(adata, filename=os.path.join(h5ad_dir, "raw_feature_bc_matrix", f"{section_name}_raw_feature_bc_matrix.h5ad"))

print("Script succesfully completed")