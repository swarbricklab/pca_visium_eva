#!/bin/bash

# --- Aim: automatically a python or R script on a specific sample

# print the date & time for the log file
now=$(date)
echo
echo "Start time: $now"

# arguments from submission file
function_script_file=$1
project_dir=$2
raw_data_dir=$3
h5ad_dir=$4
spot_anno_dir=$5
min_count=$6
min_gene=$7
section_name=$8
environment=$9
use_data=${10}

# load environment
conda activate $environment

#### # Check if the conda environment activation was successful
#### if [ $? -ne 0 ]; then
####   echo "Failed to activate conda environment: $environment"
####   exit 1
#### fi
#### 
#### # Ensure PATH is updated
#### export PATH=$(conda info --base)/envs/$environment/bin:$PATH

echo "Run script $function_script_file"

# script file 
$function_script_file \
    --project_dir $project_dir \
    --raw_data_dir $raw_data_dir \
    --h5ad_dir $h5ad_dir \
    --spot_anno_dir $spot_anno_dir \
    --min_count $min_count \
    --min_gene $min_gene \
    --section_name $section_name \
    --use_data $use_data \