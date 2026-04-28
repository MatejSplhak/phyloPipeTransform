import pandas as pd
import argparse

def main():
    parser = argparse.ArgumentParser(description='Validate mutations between PyClone-VI and CONIPHER outputs.')
    parser.add_argument('--pyclone', required=True, help='PyClone-VI postprocess TSV')
    parser.add_argument('--conipher', required=True, help='CONIPHER input TSV')
    args = parser.parse_args()

    # Read PyClone-VI data
    pyclone_df = pd.read_csv(args.pyclone, sep='\t')
    
    # In PyClone, mutation_id is typically "chr_pos" or similar. We extract it as the unique identifier.
    if 'mutation_id' not in pyclone_df.columns:
        print("Error: 'mutation_id' column not found in PyClone-VI output.")
        return
    pyclone_mutations = set(pyclone_df['mutation_id'].unique())

    # Read CONIPHER data
    conipher_df = pd.read_csv(args.conipher, sep='\t')
    
    # In CONIPHER, mutations are defined by CHR and POS.
    if 'CHR' not in conipher_df.columns or 'POS' not in conipher_df.columns:
        print("Error: 'CHR' or 'POS' column not found in CONIPHER output.")
        return
    
    # Construct matching mutation IDs: CHR_POS
    conipher_df['mutation_id'] = conipher_df['CHR'].astype(str) + '_' + conipher_df['POS'].astype(str)
    conipher_mutations = set(conipher_df['mutation_id'].unique())

    print(f"Total unique mutations in PyClone-VI: {len(pyclone_mutations)}")
    print(f"Total unique mutations in CONIPHER:   {len(conipher_mutations)}")

    # Compare
    only_in_pyclone = pyclone_mutations - conipher_mutations
    only_in_conipher = conipher_mutations - pyclone_mutations

    if not only_in_pyclone and not only_in_conipher:
        print("\nSUCCESS: Both files have the exact same set of mutations!")
    else:
        print("\nMISMATCH FOUND!")
        if only_in_pyclone:
            print(f"Mutations ONLY in PyClone-VI ({len(only_in_pyclone)}):")
            for mut in list(only_in_pyclone)[:10]:
                print(f"  - {mut}")
            if len(only_in_pyclone) > 10:
                print("  ... (showing first 10)")
                
        if only_in_conipher:
            print(f"Mutations ONLY in CONIPHER ({len(only_in_conipher)}):")
            for mut in list(only_in_conipher)[:10]:
                print(f"  - {mut}")
            if len(only_in_conipher) > 10:
                print("  ... (showing first 10)")

if __name__ == "__main__":
    main()
