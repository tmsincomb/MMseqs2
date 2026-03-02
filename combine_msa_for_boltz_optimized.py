#!/usr/bin/env python3
"""
Optimized MSA combination script for Boltz
Uses parallel processing and efficient I/O
"""

import os
import sys
from pathlib import Path
import pandas as pd
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing as mp
from functools import partial
import time

def process_single_antibody(args):
    """Process a single antibody pair - for parallel execution"""
    antibody_name, chains, msa_dir, output_dir, heavy_dir, light_dir = args
    
    heavy_name = chains['heavy']
    light_name = chains['light']
    
    if not heavy_name or not light_name:
        return f"Warning: Incomplete pair for {antibody_name}", False
    
    # Try multiple naming conventions
    # First try with the full name from chain_pairs
    heavy_msa = Path(msa_dir) / heavy_dir / f'{heavy_name}.a3m'
    light_msa = Path(msa_dir) / light_dir / f'{light_name}.a3m'
    
    # If not found, try without _H/_L suffix (actual query names)
    if not heavy_msa.exists():
        base_heavy = heavy_name.replace('_H', '')
        heavy_msa = Path(msa_dir) / heavy_dir / f'{base_heavy}.a3m'
    
    if not light_msa.exists():
        base_light = light_name.replace('_L', '')
        light_msa = Path(msa_dir) / light_dir / f'{base_light}.a3m'
    
    output_msa = Path(output_dir) / f'{antibody_name}_combined.a3m'
    
    if not heavy_msa.exists() or not light_msa.exists():
        missing = []
        if not heavy_msa.exists():
            missing.append(f"heavy: {heavy_name}")
        if not light_msa.exists():
            missing.append(f"light: {light_name}")
        return f"Warning: Missing MSA files for {antibody_name} - {', '.join(missing)}", False
    
    try:
        # Read both files at once for efficiency
        with open(heavy_msa, 'r') as h:
            heavy_content = h.read()
        with open(light_msa, 'r') as l:
            light_content = l.read()
        
        # Write combined content
        with open(output_msa, 'w') as out:
            out.write(f"# Heavy chain MSA for {antibody_name}\n")
            out.write(heavy_content)
            out.write(f"\n# Light chain MSA for {antibody_name}\n")
            out.write(light_content)
        
        return f"Created combined MSA for {antibody_name}", True
    except Exception as e:
        return f"Error processing {antibody_name}: {str(e)}", False

def combine_heavy_light_msa_parallel(chain_pairs_file, msa_dir, output_dir, use_uniref=False):
    """Combine heavy and light chain MSAs for each antibody pair using parallel processing"""
    
    start_time = time.time()
    
    # Read chain pairs efficiently
    print("Reading chain pairs...")
    pairs_df = pd.read_csv(chain_pairs_file, sep='\t')
    
    # Create output directory
    Path(output_dir).mkdir(parents=True, exist_ok=True)
    
    # Determine source directories
    heavy_dir = 'heavy_uniref' if use_uniref and (Path(msa_dir) / 'heavy_uniref').exists() else 'heavy'
    light_dir = 'light_uniref' if use_uniref and (Path(msa_dir) / 'light_uniref').exists() else 'light'
    
    # Group by antibody pair efficiently using vectorized operations
    print("Grouping antibody pairs...")
    antibody_pairs = {}
    
    # Process heavy chains
    heavy_df = pairs_df[pairs_df['chain_type'] == 'H']
    for _, row in heavy_df.iterrows():
        antibody_pairs.setdefault(row['pair_id'], {})['heavy'] = row['query_id']
    
    # Process light chains
    light_df = pairs_df[pairs_df['chain_type'] == 'L']
    for _, row in light_df.iterrows():
        antibody_pairs.setdefault(row['pair_id'], {})['light'] = row['query_id']
    
    # Prepare arguments for parallel processing
    process_args = [
        (antibody_name, chains, msa_dir, output_dir, heavy_dir, light_dir)
        for antibody_name, chains in antibody_pairs.items()
    ]
    
    # Process in parallel
    num_workers = min(mp.cpu_count(), len(process_args))
    print(f"Processing {len(antibody_pairs)} antibody pairs using {num_workers} workers...")
    
    successful = 0
    failed = 0
    
    with ProcessPoolExecutor(max_workers=num_workers) as executor:
        futures = [executor.submit(process_single_antibody, args) for args in process_args]
        
        for future in as_completed(futures):
            message, success = future.result()
            if success:
                successful += 1
                if successful % 100 == 0:
                    print(f"  Processed {successful}/{len(antibody_pairs)} pairs...")
            else:
                failed += 1
                print(message)
    
    elapsed = time.time() - start_time
    print(f"\n✓ Processed {len(antibody_pairs)} antibody pairs in {elapsed:.2f} seconds")
    print(f"  Successful: {successful}, Failed: {failed}")
    print(f"  Speed: {len(antibody_pairs)/elapsed:.1f} pairs/second")
    
    return successful, failed

if __name__ == "__main__":
    import argparse
    
    parser = argparse.ArgumentParser(description="Combine heavy and light chain MSAs for Boltz")
    parser.add_argument('--pairs', default='output/metadata/chain_pairs.tsv', 
                       help='Chain pairs TSV file')
    parser.add_argument('--msa-dir', default='output/msa', 
                       help='Directory containing MSA files')
    parser.add_argument('--output-dir', default='output/msa/combined_for_boltz',
                       help='Output directory for combined MSAs')
    parser.add_argument('--use-uniref', action='store_true',
                       help='Use UniRef MSAs if available')
    args = parser.parse_args()
    
    # Auto-detect UniRef if not specified
    if not args.use_uniref:
        args.use_uniref = os.path.exists(os.path.join(args.msa_dir, 'heavy_uniref'))
    
    successful, failed = combine_heavy_light_msa_parallel(
        args.pairs, 
        args.msa_dir, 
        args.output_dir,
        args.use_uniref
    )
    
    if args.use_uniref:
        print("Used UniRef90 MSAs for better sequence diversity")
    else:
        print("Used PDB MSAs (consider downloading UniRef90 for better results)")