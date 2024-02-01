# This scripts contains paths for quick interactive testing of scripts on specific samples

import os

# --- Arguments
project_dir = "/share/ScratchGeneral/sopvan/datasets/pca_visium_eva"

data_dir = os.path.join(project_dir, 'data')
res_dir = os.path.join(project_dir, "results")
h5ad_dir = os.path.join(project_dir, "data/processed/anndata_objects")
sample_id = "A1_20033"
raw_data_dir=os.path.join(project_dir, 'data', 'processed', 'spaceranger_outs')

seed=42

min_count=1000
min_gene=100

min_spots=3

use_data='log_norm'             # which data normalisation to use for clustering (SCT or log_norm)

today = '20230309'