#!/usr/bin/env python3
"""Optimized merge of heavy and light chain MMseqs2 results"""

import argparse
import pandas as pd
from pathlib import Path
import time

def merge_results(input_dir='.', output_path='combined_results.tsv'):
    """Merge heavy and light chain results efficiently using pandas"""
    
    start_time = time.time()
    
    heavy_path = Path(input_dir) / 'heavy_results.tsv'
    light_path = Path(input_dir) / 'light_results.tsv'
    
    print("Reading heavy chain results...")
    # Read with specific column names to match MMseqs2 output
    col_names = ['query', 'target', 'pident', 'alnlen', 'mismatch', 
                 'gapopen', 'qstart', 'qend', 'tstart', 'tend', 'evalue', 'bits']
    
    # Read heavy chains efficiently
    heavy_df = pd.read_csv(heavy_path, sep='\t', header=None, names=col_names,
                           dtype={'query': str, 'target': str})
    heavy_df['query'] = heavy_df['query'] + '_H'
    heavy_df.insert(2, 'chain_type', 'H')
    
    print("Reading light chain results...")
    # Read light chains efficiently
    light_df = pd.read_csv(light_path, sep='\t', header=None, names=col_names,
                          dtype={'query': str, 'target': str})
    light_df['query'] = light_df['query'] + '_L'
    light_df.insert(2, 'chain_type', 'L')
    
    print("Merging results...")
    # Combine efficiently
    combined_df = pd.concat([heavy_df, light_df], ignore_index=True)
    
    # Sort by query and evalue for better downstream processing
    combined_df.sort_values(['query', 'evalue'], inplace=True)
    
    print(f"Writing {len(combined_df)} combined results...")
    # Write with header
    combined_df.to_csv(output_path, sep='\t', index=False, float_format='%.2e')
    
    elapsed = time.time() - start_time
    print(f"✓ Merged {len(heavy_df)} heavy + {len(light_df)} light chain results in {elapsed:.2f} seconds")
    print(f"  Speed: {len(combined_df)/elapsed:.0f} results/second")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('--input-dir', default='.', help='Input directory with heavy/light results')
    parser.add_argument('--output', default='combined_results.tsv', help='Output file path')
    args = parser.parse_args()
    merge_results(args.input_dir, args.output)