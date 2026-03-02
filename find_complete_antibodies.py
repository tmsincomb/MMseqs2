#!/usr/bin/env python3
"""
Find complete antibody structures (with both heavy and light chains)
Optimized with pandas for speed
"""

import argparse
import pandas as pd
import time

def find_complete_antibodies(input_path='combined_results_fixed.tsv', output_path='antibodies_with_pairs.txt'):
    """Find PDB entries with both H and L chains efficiently"""
    
    start_time = time.time()
    
    print("Reading combined results...")
    df = pd.read_csv(input_path, sep='\t')
    
    # Extract antibody name and PDB ID efficiently
    df['antibody'] = df['query'].str.replace(r'_[HL]$', '', regex=True)
    df['pdb_id'] = df['target'].str.split('_').str[0].str.upper()
    
    print("Finding complete antibodies...")
    # Get chain types for each antibody-PDB combination
    grouped = df.groupby(['antibody', 'pdb_id'])['chain_type'].apply(set).reset_index()
    grouped['has_both'] = grouped['chain_type'].apply(lambda x: 'H' in x and 'L' in x)
    
    # Filter for complete pairs
    complete = grouped[grouped['has_both']]
    
    # Aggregate PDBs per antibody
    antibody_pdbs = complete.groupby('antibody')['pdb_id'].apply(list).reset_index()
    antibody_pdbs['n_shared'] = antibody_pdbs['pdb_id'].apply(len)
    antibody_pdbs.sort_values('n_shared', ascending=False, inplace=True)
    
    # Display results
    print("Antibodies with Complete Heavy+Light Chain Matches in Same PDB Entry:")
    print("=" * 80)
    
    for i, row in antibody_pdbs.head(20).iterrows():
        pdbs = ', '.join(row['pdb_id'][:5])
        if row['n_shared'] > 5:
            pdbs += f" (+{row['n_shared']-5} more)"
        print(f"{i+1:3}. {row['antibody'][:40]:<40} → {pdbs}")
    
    total_antibodies = df['antibody'].nunique()
    print(f"\nTotal antibodies with complete structures: {len(antibody_pdbs)}/{total_antibodies}")
    
    # Save results
    with open(output_path, 'w') as f:
        for _, row in antibody_pdbs.iterrows():
            f.write(f"{row['antibody']}\t{','.join(row['pdb_id'])}\n")
    
    elapsed = time.time() - start_time
    print(f"✓ Found {len(antibody_pdbs)} complete antibodies in {elapsed:.2f} seconds")
    print(f"  Speed: {len(df)/elapsed:.0f} records/second")
    print(f"Saved complete antibody list to {output_path}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', default='combined_results_fixed.tsv', help='Input fixed results')
    parser.add_argument('--output', default='antibodies_with_pairs.txt', help='Output pairs file')
    args = parser.parse_args()
    find_complete_antibodies(args.input, args.output)