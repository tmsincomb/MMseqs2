#!/usr/bin/env python3
"""Find antibodies where both heavy and light chains hit the same PDB entry"""

import csv
import argparse
from collections import defaultdict

def find_complete_antibodies(input_path='combined_results_fixed.tsv', output_path='antibodies_with_pairs.txt'):
    # Read combined results
    heavy_hits = defaultdict(set)
    light_hits = defaultdict(set)
    
    with open(input_path, 'r') as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            query = row['query']
            target = row['target']
            
            # Extract PDB ID from target
            pdb_id = target.split('_')[0].upper() if '_' in target else target[:4].upper()
            
            # Separate heavy and light
            if '_H' in query:
                antibody_name = query.replace('_H', '')
                heavy_hits[antibody_name].add(pdb_id)
            elif '_L' in query:
                antibody_name = query.replace('_L', '')
                light_hits[antibody_name].add(pdb_id)
    
    # Find antibodies with both chains hitting same PDB
    complete_antibodies = []
    for antibody in heavy_hits:
        if antibody in light_hits:
            shared_pdbs = heavy_hits[antibody].intersection(light_hits[antibody])
            if shared_pdbs:
                complete_antibodies.append({
                    'antibody': antibody,
                    'shared_pdbs': list(shared_pdbs),
                    'n_shared': len(shared_pdbs)
                })
    
    # Sort by number of shared PDBs
    complete_antibodies.sort(key=lambda x: x['n_shared'], reverse=True)
    
    # Display results
    print("Antibodies with Complete Heavy+Light Chain Matches in Same PDB Entry:")
    print("=" * 80)
    
    for i, item in enumerate(complete_antibodies[:20], 1):
        pdbs = ', '.join(item['shared_pdbs'][:5])
        if item['n_shared'] > 5:
            pdbs += f" (+{item['n_shared']-5} more)"
        print(f"{i:3}. {item['antibody'][:40]:<40} → {pdbs}")
    
    print(f"\nTotal antibodies with complete structures: {len(complete_antibodies)}/{len(heavy_hits)}")
    
    # Save list for bonus scoring
    with open(output_path, 'w') as f:
        for item in complete_antibodies:
            f.write(f"{item['antibody']}\t{','.join(item['shared_pdbs'])}\n")
    
    print(f"Saved complete antibody list to {output_path}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', default='combined_results_fixed.tsv', help='Input fixed results')
    parser.add_argument('--output', default='antibodies_with_pairs.txt', help='Output pairs file')
    args = parser.parse_args()
    find_complete_antibodies(args.input, args.output)