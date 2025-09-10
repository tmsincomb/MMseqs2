#!/usr/bin/env python3
"""Merge heavy and light chain MMseqs2 results with chain type markers"""

import csv
import argparse
import os

def merge_results(input_dir='.', output_path='combined_results.tsv'):
    # Read and process heavy chain results
    heavy_path = os.path.join(input_dir, 'heavy_results.tsv')
    light_path = os.path.join(input_dir, 'light_results.tsv')
    
    with open(heavy_path, 'r') as f, open(output_path, 'w') as out:
        reader = csv.reader(f, delimiter='\t')
        writer = csv.writer(out, delimiter='\t')
        
        # Write header with chain type column
        writer.writerow(['query', 'target', 'chain_type', 'pident', 'alnlen', 'mismatch', 
                        'gapopen', 'qstart', 'qend', 'tstart', 'tend', 'evalue', 'bits'])
        
        # Process heavy chains
        for row in reader:
            if len(row) >= 12:
                # Add '_H' to query name and 'H' as chain type
                new_row = [row[0] + '_H', row[1], 'H'] + row[2:]
                writer.writerow(new_row)
        
        # Process light chains
        with open(light_path, 'r') as lf:
            light_reader = csv.reader(lf, delimiter='\t')
            for row in light_reader:
                if len(row) >= 12:
                    # Add '_L' to query name and 'L' as chain type
                    new_row = [row[0] + '_L', row[1], 'L'] + row[2:]
                    writer.writerow(new_row)
    
    # Count results
    with open(output_path, 'r') as f:
        lines = sum(1 for _ in f) - 1  # Subtract header
    
    print(f"Merged {lines} total results (heavy + light) into {output_path}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('--input-dir', default='.', help='Input directory with heavy/light results')
    parser.add_argument('--output', default='combined_results.tsv', help='Output file path')
    args = parser.parse_args()
    merge_results(args.input_dir, args.output)