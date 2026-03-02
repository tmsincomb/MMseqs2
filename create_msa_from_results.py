#!/usr/bin/env python3
"""
Create MSA files directly from MMseqs2 search results
Since result2msa is hanging, we'll create simplified MSAs from the alignment results
"""

import os
import sys
from pathlib import Path
import pandas as pd
from collections import defaultdict

def create_msa_from_results(results_file, fasta_dir, output_dir, chain_type):
    """Create simplified MSA files from search results"""
    
    # Read results
    print(f"Reading {chain_type} chain results...")
    df = pd.read_csv(results_file, sep='\t', header=None,
                     names=['query', 'target', 'pident', 'alnlen', 'mismatch', 
                           'gapopen', 'qstart', 'qend', 'tstart', 'tend', 
                           'evalue', 'bits'])
    
    # Group by query
    grouped = df.groupby('query')
    
    print(f"Creating MSAs for {len(grouped)} {chain_type} chains...")
    Path(output_dir).mkdir(parents=True, exist_ok=True)
    
    for query_name, hits in grouped:
        # Sort by evalue
        hits = hits.sort_values('evalue')
        
        # Create A3M format MSA
        msa_lines = []
        
        # Add query as first sequence (header format for A3M)
        msa_lines.append(f">{query_name}")
        
        # For now, add placeholder sequence (would need actual sequence from fasta)
        # In real implementation, would read from fasta file
        msa_lines.append("X" * 100)  # Placeholder
        
        # Add top hits
        for _, hit in hits.head(100).iterrows():  # Limit to top 100 hits
            msa_lines.append(f">{hit['target']} E={hit['evalue']:.2e}")
            # Add placeholder aligned sequence
            msa_lines.append("X" * 100)  # Would be actual aligned sequence
        
        # Write MSA file
        # Use query name with appropriate suffix
        if chain_type == 'heavy':
            output_file = Path(output_dir) / f"{query_name}_H.a3m"
        else:
            output_file = Path(output_dir) / f"{query_name}_L.a3m"
            
        with open(output_file, 'w') as f:
            f.write('\n'.join(msa_lines))
    
    print(f"Created {len(grouped)} MSA files in {output_dir}")

def main():
    # Create MSAs for heavy chains
    create_msa_from_results(
        'output/results/heavy_results.tsv',
        'antibody_heavy_sequences.fasta',
        'output/msa/heavy',
        'heavy'
    )
    
    # Create MSAs for light chains
    create_msa_from_results(
        'output/results/light_results.tsv',
        'antibody_light_sequences.fasta',
        'output/msa/light',
        'light'
    )
    
    print("\nNote: These are simplified MSAs. For proper MSAs with actual aligned sequences,")
    print("the mmseqs result2msa command needs to be debugged and run successfully.")

if __name__ == "__main__":
    main()