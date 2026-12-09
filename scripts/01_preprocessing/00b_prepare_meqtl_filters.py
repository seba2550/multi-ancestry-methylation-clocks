import os
PROJECT_ROOT = os.environ.get("PROJECT_ROOT", ".")  # repo root; see README
"""
00b_prepare_meqtl_filters.py
Prepares meQTL keep indices by intersecting the 410,919 CpGs with the
four meQTL filter lists (p < 0.05) and saving the kept CpG indices.
"""
from pathlib import Path

PROJECT_ROOT = Path(PROJECT_ROOT)
DATA_DIR = PROJECT_ROOT / "data/processed/learning_curve_data"
MEQTL_DIR = PROJECT_ROOT / "Aim_2_v2/two_clock_methylation/data/meqtl/tagged/p_lt_0.05"

def main():
    print("=" * 60)
    # 1. Load learning curve CpG names
    cpg_names_file = DATA_DIR / "clock_combined_full_eur_cpg_names.txt"
    print(f"Loading learning curve CpG names from: {cpg_names_file}")
    with open(cpg_names_file) as f:
        cpgs = [line.strip() for line in f if line.strip()]
    
    n_total = len(cpgs)
    print(f"Loaded {n_total} CpGs in the learning curve feature space.")
    
    # Create index mapping for fast lookup
    cpg_to_idx = {cpg: i for i, cpg in enumerate(cpgs)}
    
    # 2. Process each filter condition
    filters = ["baseline", "uk", "genoa", "cosmo", "union_any"]
    
    summary = []
    
    for flt in filters:
        if flt == "baseline":
            # Keep all CpGs
            keep_indices = list(range(n_total))
            raw_count = 0
            overlap_count = n_total
        else:
            filter_file = MEQTL_DIR / f"filter_{flt}.txt"
            print(f"\nProcessing filter: {flt} ({filter_file})")
            
            with open(filter_file) as f:
                filter_cpgs = set(line.strip() for line in f if line.strip())
            
            raw_count = len(filter_cpgs)
            
            # The filter list contains CpGs to REMOVE.
            # So we keep CpGs that are NOT in the filter list.
            keep_indices = [i for i, cpg in enumerate(cpgs) if cpg not in filter_cpgs]
            overlap_count = n_total - len(keep_indices)
            
        # Write keep indices to file (one per line)
        out_file = DATA_DIR / f"meqtl_keep_indices_{flt}.txt"
        with open(out_file, "w") as f:
            for idx in keep_indices:
                f.write(f"{idx}\n")
                
        print(f"  Saved {len(keep_indices)} keep indices to {out_file}")
        summary.append({
            "filter": flt,
            "raw_count": raw_count,
            "overlap_count": overlap_count,
            "remaining_count": len(keep_indices)
        })
        
    print("\n" + "=" * 60)
    print("  SUMMARY OF CpG FILTERING")
    print("=" * 60)
    print(f"{'Filter':<12} | {'Raw Filter Count':<16} | {'Overlap to Remove':<17} | {'CpGs Remaining':<14}")
    print("-" * 68)
    for row in summary:
        print(f"{row['filter']:<12} | {row['raw_count']:<16,d} | {row['overlap_count']:<17,d} | {row['remaining_count']:<14,d}")
    print("=" * 60)

if __name__ == "__main__":
    main()
