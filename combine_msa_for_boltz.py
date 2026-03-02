#!/usr/bin/env python3
import os
import sys
from pathlib import Path
import pandas as pd

def combine_heavy_light_msa(chain_pairs_file, msa_dir, output_dir, use_uniref=False):
    """Combine heavy and light chain MSAs for each antibody pair."""
    
    # Read chain pairs
    pairs_df = pd.read_csv(chain_pairs_file, sep='\t')
    
    # Create output directory
    Path(output_dir).mkdir(parents=True, exist_ok=True)
    
    # Determine source directory
    heavy_dir = 'heavy_uniref' if use_uniref and Path(msa_dir) / 'heavy_uniref' else 'heavy'
    light_dir = 'light_uniref' if use_uniref and Path(msa_dir) / 'light_uniref' else 'light'
    
    for _, row in pairs_df.iterrows():
        antibody_name = row['antibody_name']
        heavy_name = row['heavy_chain']
        light_name = row['light_chain']
        
        heavy_msa = Path(msa_dir) / heavy_dir / f'{heavy_name}.a3m'
        light_msa = Path(msa_dir) / light_dir / f'{light_name}.a3m'
        output_msa = Path(output_dir) / f'{antibody_name}_combined.a3m'
        
        if heavy_msa.exists() and light_msa.exists():
            with open(output_msa, 'w') as out:
                # Write heavy chain MSA
                with open(heavy_msa, 'r') as h:
                    out.write(f"# Heavy chain MSA for {antibody_name}\n")
                    out.write(h.read())
                
                # Write light chain MSA
                with open(light_msa, 'r') as l:
                    out.write(f"\n# Light chain MSA for {antibody_name}\n")
                    out.write(l.read())
            
            print(f"Created combined MSA for {antibody_name}")
        else:
            print(f"Warning: Missing MSA files for {antibody_name}")

if __name__ == "__main__":
    # Try UniRef MSAs first if available, fall back to PDB MSAs
    use_uniref = os.path.exists('output/msa/heavy_uniref')
    
    combine_heavy_light_msa(
        'output/metadata/chain_pairs.tsv',
        'output/msa',
        'output/msa/combined_for_boltz',
        use_uniref=use_uniref
    )
    
    if use_uniref:
        print("Used UniRef90 MSAs for better sequence diversity")
    else:
        print("Used PDB MSAs (consider downloading UniRef90 for better results)")
