#!/bin/bash
# Runs inside the GSE55763 workspace (relative data/ paths)
cd "${PROJECT_ROOT:-.}/Aim_2_v2/two_clock_methylation" || exit 1
set -e

# Base directory relative to where the script is run (expected to be Aim_2_v2/two_clock_methylation)
DATA_DIR="data/external"
LOG_DIR="logs/acquisition"

gses=("GSE51032" "GSE121633" "GSE50660" "GSE147740" "GSE55763")

echo "Starting metadata downloads..." > "${LOG_DIR}/metadata_download.log"

for gse in "${gses[@]}"; do
  # Extract the numeric part by removing "GSE"
  num_part="${gse#GSE}"
  # Remove the last 3 digits
  prefix_num="${num_part%???}"
  # Construct the series directory name
  series_dir="GSE${prefix_num}nnn"
  
  base_url="ftp://ftp.ncbi.nlm.nih.gov/geo/series/${series_dir}/${gse}/matrix/"
  
  echo "Fetching matrix listing for $gse from $base_url ..."
  
  # Fetch listing and grep for series_matrix.txt.gz filenames
  files=$(wget --tries=5 --wait=10 -q -O - "$base_url" | grep -o 'GSE[^/"]*series_matrix\.txt\.gz' | sort -u || true)
  
  if [ -z "$files" ]; then
    echo "Warning: No series matrix files found for $gse at $base_url" | tee -a "${LOG_DIR}/metadata_download.log"
    continue
  fi
  
  for file in $files; do
    echo "Downloading $file for $gse..." | tee -a "${LOG_DIR}/metadata_download.log"
    out_file="${DATA_DIR}/${gse}/${file}"
    wget --tries=5 --wait=10 -O "$out_file" "${base_url}${file}" 2>> "${LOG_DIR}/metadata_download.log" || {
      echo "Warning: Failed to download ${base_url}${file}" | tee -a "${LOG_DIR}/metadata_download.log"
    }
    
    # Check if file downloaded and is not empty
    if [ ! -s "$out_file" ]; then
        echo "Warning: Downloaded file $out_file is empty." | tee -a "${LOG_DIR}/metadata_download.log"
    fi
  done
done

echo "Metadata downloads complete."
