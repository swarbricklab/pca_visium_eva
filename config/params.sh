# Parameters for submission scripts (submit_universal.sh & submit_dict.sh)

# Project name
project_name="pca_visium_eva"

# --- Directories

cwd=$(pwd)


# Paths to downstream scripts

# Get the project directory (root)
# Use dirname to get one directory up (assuming the scripts folder is one down from the root)
project_dir=$(dirname "$cwd")
raw_data_dir="$project_dir/data/processed/spaceranger_outs"
h5ad_dir="$project_dir/data/processed/anndata_objects" # Path to the h5ad files (anndata objects)
# res_dir="$project_dir/results"
spot_anno_dir="$project_dir/data/spot_annotations"

# Other arguments (for qc)
min_count=1000
min_gene=200
# min_spots=3

# Environment to use
environment="pca-visium"


# Which data to use - different normalization methods: SCTransform or scanpy's log norm
use_data="log_norm" # which data to use (either 'SCT' or 'log_norm')


# Seed
seed=42


log_dir="$project_dir/logs"
mkdir -p $log_dir

# Visium sample sheet: contains the names of the visium samples
config_dir="$project_dir/config"
visium_sample_sheet="$config_dir/20240716_sample_sheet.csv"