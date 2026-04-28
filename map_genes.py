import pandas as pd
import os

# Define file paths
# Adjust these paths if necessary
source_file = r"..\v4_facets\annotated_vaf_results_pyclone-vi-spark.csv"
target_file = r"output\clusteringResults\P1\annotated_vaf_results_pyclone-vi-merged.csv"
output_file = r"output\clusteringResults\P1\annotated_vaf_results_pyclone-vi-merged_mapped.csv"

def map_genes():
    print(f"Reading source: {source_file}")
    if not os.path.exists(source_file):
        print(f"Error: Source file not found at {source_file}")
        return

    print(f"Reading target: {target_file}")
    if not os.path.exists(target_file):
        print(f"Error: Target file not found at {target_file}")
        return

    try:
        # Load datasets
        df_source = pd.read_csv(source_file)
        df_target = pd.read_csv(target_file)

        # Columns to map
        cols_to_map = ['mutation_id', 'gene_name', 'is_driver']
        
        # Check if columns exist in source
        missing_cols = [c for c in cols_to_map if c not in df_source.columns]
        if missing_cols:
            print(f"Error: Missing columns in source file: {missing_cols}")
            return

        # Prepare source subset
        df_map = df_source[cols_to_map].drop_duplicates(subset=['mutation_id'])

        # Remove existing gene_name/is_driver cols from target to avoid duplicates/confusion if they exist
        if 'gene_name' in df_target.columns:
            df_target = df_target.drop(columns=['gene_name'])
        if 'is_driver' in df_target.columns:
            df_target = df_target.drop(columns=['is_driver'])

        # Merge
        print("Merging data...")
        df_merged = pd.merge(df_target, df_map, on='mutation_id', how='left')

        # Save
        print(f"Saving to: {output_file}")
        df_merged["sample_id"] = "P1"
        df_merged.to_csv(output_file, index=False)
        print("Done!")

    except Exception as e:
        print(f"An error occurred: {e}")

if __name__ == "__main__":
    map_genes()
