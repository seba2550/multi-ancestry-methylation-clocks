#!/bin/bash
# Runs inside the GSE55763 workspace (relative data/ paths)
cd "${PROJECT_ROOT:-.}/Aim_2_v2/two_clock_methylation" || exit 1
set -e

DATA_DIR="data/external"
LOG_DIR="logs/acquisition"

gses=("GSE51032" "GSE121633" "GSE50660" "GSE147740" "GSE55763")

echo "Starting beta matrix downloads..." > "${LOG_DIR}/beta_download.log"
> "${LOG_DIR}/beta_status.txt"

for gse in "${gses[@]}"; do
  num_part="${gse#GSE}"
  prefix_num="${num_part%???}"
  series_dir="GSE${prefix_num}nnn"
  
  base_url="ftp://ftp.ncbi.nlm.nih.gov/geo/series/${series_dir}/${gse}/suppl/"
  list_file="${LOG_DIR}/${gse}_suppl_listing.txt"
  
  echo "Fetching suppl listing for $gse from $base_url ..."
  
  # Fetch HTML listing, extract hrefs, get basenames, then sort unique
  wget --tries=5 --wait=10 -q -O - "$base_url" | sed -n 's/.*href="\([^"]*\)".*/\1/p' | sed 's|^.*/||' | grep -v '^$' | sort -u > "$list_file" || true
  
  if [ ! -s "$list_file" ]; then
      echo "Warning: No supplementary listing found for $gse" | tee -a "${LOG_DIR}/beta_download.log"
      echo "$gse: NO_MATRIX_FOUND" >> "${LOG_DIR}/beta_status.txt"
      continue
  fi

  to_download=""
  status=""
  
  beta_file=$(grep -i -E '(beta|bval|methylation).*\.(txt\.gz|csv\.gz|tsv\.gz|xlsx|tar)$' "$list_file" | head -n 1 || true)
  if [ -n "$beta_file" ]; then
      to_download="$beta_file"
      status="DOWNLOADED"
  else
      mval_file=$(grep -i -E '(mval|M_value).*\.(txt\.gz|csv\.gz|tsv\.gz|xlsx|tar)$' "$list_file" | head -n 1 || true)
      if [ -n "$mval_file" ]; then
          to_download="$mval_file"
          status="M_VALUE_DOWNLOADED"
      else
          norm_file=$(grep -i -E '(normalized|processed|signal).*\.(txt\.gz|csv\.gz|tsv\.gz|xlsx|tar)$' "$list_file" | head -n 1 || true)
          if [ -n "$norm_file" ]; then
              to_download="$norm_file"
              status="DOWNLOADED_MANUAL_CHECK"
          else
              idat_files=$(grep -i -E '\.(idat|idat\.gz)$' "$list_file" || true)
              if [ -n "$idat_files" ]; then
                  status="IDAT_ONLY"
              else
                  status="NO_MATRIX_FOUND"
              fi
          fi
      fi
  fi
  
  echo "$gse: $status" >> "${LOG_DIR}/beta_status.txt"
  
  if [ -n "$to_download" ]; then
      echo "Downloading $to_download for $gse..." | tee -a "${LOG_DIR}/beta_download.log"
      out_file="${DATA_DIR}/${gse}/${to_download}"
      wget --tries=5 --wait=10 -O "$out_file" "${base_url}${to_download}" 2>> "${LOG_DIR}/beta_download.log" || {
          echo "Warning: Failed to download ${to_download} for ${gse}" | tee -a "${LOG_DIR}/beta_download.log"
      }
      
      if [ -s "$out_file" ]; then
          if [[ "$out_file" == *.gz ]]; then
              if gzip -t "$out_file" 2>/dev/null; then
                  echo "$gse: gzip integrity check PASSED" >> "${LOG_DIR}/beta_download.log"
              else
                  echo "$gse: gzip integrity check FAILED for $out_file" >> "${LOG_DIR}/beta_download.log"
              fi
          fi
      else
          echo "$gse: file is empty $out_file" >> "${LOG_DIR}/beta_download.log"
      fi
  fi
done

echo "Beta downloads complete."
