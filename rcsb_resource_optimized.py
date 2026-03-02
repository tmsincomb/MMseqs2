#!/usr/bin/env python3
"""
Optimized RCSB-like relevance scoring for MMseqs2 results
Uses pandas vectorization and parallel processing for speed
"""

import argparse
import numpy as np
import pandas as pd
from pathlib import Path
from datetime import datetime
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing as mp
import time

def sigmoid(x):
    """Vectorized sigmoid function"""
    return 1.0 / (1.0 + np.exp(-np.clip(x, -60, 60)))

def read_mmseqs_optimized(path):
    """Read MMseqs2 results efficiently with pandas"""
    # Detect header columns
    with open(path, 'r') as f:
        header = f.readline().strip().split('\t')
    
    # Map common column aliases
    col_mapping = {
        'query': ['query', 'qheader', 'qseqid', 'qId'],
        'target': ['target', 'theader', 'sseqid', 'tId', 'target_id'],
        'evalue': ['evalue', 'eVal', 'Evalue', 'eval'],
        'bits': ['bits', 'bitscore', 'bitScore', 'bit'],
        'pident': ['pident', 'pIdent', 'ident', 'identity'],
        'qcov': ['qcov', 'qcovhsp', 'qCov', 'qcovs'],
        'tcov': ['tcov', 'tcovhsp', 'tCov', 'tcovs'],
        'alnlen': ['alnlen', 'alnLen', 'length']
    }
    
    # Find actual column names
    actual_cols = {}
    for std_name, aliases in col_mapping.items():
        for col in header:
            if col in aliases:
                actual_cols[col] = std_name
                break
    
    # Read with optimized dtypes
    df = pd.read_csv(path, sep='\t', 
                     dtype={'query': str, 'target': str},
                     na_values=['', 'nan', 'NaN', 'NA'])
    
    # Rename columns to standard names
    df.rename(columns=actual_cols, inplace=True)
    
    # Ensure target is uppercase
    df['target'] = df['target'].str.upper()
    
    return df

def read_metadata_optimized(path):
    """Read metadata efficiently"""
    if not path or not Path(path).exists():
        return pd.DataFrame()
    
    # Detect delimiter
    with open(path, 'r') as f:
        sample = f.read(1024)
        delim = '\t' if sample.count('\t') >= sample.count(',') else ','
    
    df = pd.read_csv(path, sep=delim)
    
    # Standardize column names
    if 'pdb_id' in df.columns:
        df.rename(columns={'pdb_id': 'entry_id'}, inplace=True)
    elif 'entry' in df.columns:
        df.rename(columns={'entry': 'entry_id'}, inplace=True)
    
    if 'entry_id' in df.columns:
        df['entry_id'] = df['entry_id'].str.upper()
    
    # Parse dates efficiently
    if 'release_date' in df.columns:
        df['release_date'] = pd.to_datetime(df['release_date'], errors='coerce')
    
    return df

def compute_quality_scores_vectorized(meta_df):
    """Compute quality scores for all entries at once"""
    if meta_df.empty:
        return pd.Series(dtype=float)
    
    scores = pd.Series(0.0, index=meta_df.index)
    
    # Method scoring (vectorized)
    if 'method' in meta_df.columns:
        method_upper = meta_df['method'].str.upper().fillna('')
        scores += np.where(method_upper.str.contains('X-RAY'), 0.34,
                  np.where(method_upper.str.contains('ELECTRON'), 0.306,
                  np.where(method_upper.str.contains('NMR'), 0.238, 0.17)))
    
    # Resolution scoring (vectorized)
    if 'resolution' in meta_df.columns:
        res = meta_df['resolution'].fillna(4.0).clip(0.6, 4.0)
        res_norm = 1.0 - (res - 0.6) / (4.0 - 0.6)
        scores += 0.33 * res_norm
    
    # Recency scoring (vectorized)
    if 'release_date' in meta_df.columns:
        now = pd.Timestamp.now()
        years = (now - meta_df['release_date']).dt.days / 365.25
        years = years.fillna(15.0).clip(0, 15)
        rec_norm = 1.0 - years / 15.0
        scores += 0.33 * rec_norm
    
    return scores.clip(0, 1)

def process_query_batch(args):
    """Process a batch of queries in parallel"""
    query_hits, meta_df, weights, pair_bonus, pairs_df, topk = args
    
    results = []
    
    for query, hits_df in query_hits:
        # Normalize scores within query
        bits_min, bits_max = hits_df['bits'].min(), hits_df['bits'].max()
        if bits_max > bits_min:
            hits_df['bits_norm'] = (hits_df['bits'] - bits_min) / (bits_max - bits_min)
        else:
            hits_df['bits_norm'] = 0.0
        
        # Log E-value normalization
        log_e = -np.log10(hits_df['evalue'] + 1e-200)
        log_e_min, log_e_max = log_e.min(), log_e.max()
        if log_e_max > log_e_min:
            hits_df['logE_norm'] = (log_e - log_e_min) / (log_e_max - log_e_min)
        else:
            hits_df['logE_norm'] = 0.0
        
        # Identity and coverage
        hits_df['ident'] = hits_df['pident'].fillna(0) / 100.0
        
        qcov = hits_df['qcov'].fillna(0)
        tcov = hits_df['tcov'].fillna(0)
        # Auto-scale if percentages
        qcov = np.where(qcov > 1.0, qcov * 0.01, qcov)
        tcov = np.where(tcov > 1.0, tcov * 0.01, tcov)
        hits_df['cov'] = np.minimum(qcov, tcov)
        
        # Get quality scores
        if not meta_df.empty:
            hits_df = hits_df.merge(
                meta_df[['entry_id', 'quality_score']], 
                left_on='target', right_on='entry_id', 
                how='left'
            )
            hits_df['quality_score'] = hits_df['quality_score'].fillna(0)
        else:
            hits_df['quality_score'] = 0.0
        
        # Compute linear combination
        hits_df['linear'] = (
            weights[0] * hits_df['bits_norm'] +
            weights[1] * hits_df['logE_norm'] +
            weights[2] * (hits_df['ident'] * hits_df['cov']) +
            weights[3] * hits_df['quality_score']
        )
        
        # Add pair bonus if applicable
        hits_df['pair_bonus'] = 0.0
        if not pairs_df.empty and query in pairs_df['query_id'].values:
            pair_info = pairs_df[pairs_df['query_id'] == query].iloc[0]
            pair_id = pair_info['pair_id']
            
            # Get queries for this pair
            pair_queries = pairs_df[pairs_df['pair_id'] == pair_id]['query_id'].values
            if len(pair_queries) == 2:
                other_query = [q for q in pair_queries if q != query][0]
                # Check if both hit same targets
                if other_query in [q for q, _ in query_hits]:
                    other_hits = next((h for q, h in query_hits if q == other_query), None)
                    if other_hits is not None:
                        shared_targets = set(hits_df['target']) & set(other_hits['target'])
                        hits_df.loc[hits_df['target'].isin(shared_targets), 'pair_bonus'] = pair_bonus
        
        # Apply sigmoid
        hits_df['score'] = sigmoid(hits_df['linear'] + weights[4] * hits_df['pair_bonus'])
        
        # Rank and filter
        hits_df.sort_values('score', ascending=False, inplace=True)
        if topk:
            hits_df = hits_df.head(topk)
        
        hits_df['rank'] = range(1, len(hits_df) + 1)
        
        results.append(hits_df)
    
    return pd.concat(results, ignore_index=True) if results else pd.DataFrame()

def compute_scores_optimized(hits_df, meta_df, weights, pair_bonus=0.15, pairs_df=None, topk=None):
    """Compute scores using parallel processing"""
    
    start_time = time.time()
    
    # Precompute quality scores for all metadata entries
    if not meta_df.empty:
        meta_df['quality_score'] = compute_quality_scores_vectorized(meta_df)
    
    # Group by query
    grouped = list(hits_df.groupby('query'))
    
    # Split into batches for parallel processing
    num_workers = min(mp.cpu_count(), len(grouped))
    batch_size = max(1, len(grouped) // (num_workers * 4))  # Create more batches than workers
    
    batches = []
    for i in range(0, len(grouped), batch_size):
        batch = grouped[i:i+batch_size]
        batches.append((batch, meta_df, weights, pair_bonus, pairs_df, topk))
    
    print(f"Processing {len(grouped)} queries in {len(batches)} batches using {num_workers} workers...")
    
    # Process batches in parallel
    results = []
    with ProcessPoolExecutor(max_workers=num_workers) as executor:
        futures = [executor.submit(process_query_batch, batch) for batch in batches]
        
        for future in as_completed(futures):
            result = future.result()
            if not result.empty:
                results.append(result)
    
    # Combine results
    final_df = pd.concat(results, ignore_index=True) if results else pd.DataFrame()
    
    elapsed = time.time() - start_time
    print(f"✓ Scored {len(final_df)} hits in {elapsed:.2f} seconds")
    print(f"  Speed: {len(final_df)/elapsed:.0f} hits/second")
    
    return final_df

def main():
    parser = argparse.ArgumentParser(description="Optimized RCSB-like relevance scoring")
    parser.add_argument("--mmseqs", required=True, help="MMseqs2 TSV results")
    parser.add_argument("--metadata", default=None, help="Structure metadata CSV/TSV")
    parser.add_argument("--pairs", default=None, help="Chain pairing TSV")
    parser.add_argument("--topk", type=int, default=10, help="Keep top-k per query")
    parser.add_argument("--out", required=True, help="Output TSV path")
    parser.add_argument("--weights", default="0.35,0.25,0.20,0.15,0.05",
                       help="Weights: bits,logE,identcov,quality,pair")
    parser.add_argument("--pair-bonus", type=float, default=0.15,
                       help="Bonus for paired hits")
    
    args = parser.parse_args()
    
    # Parse weights
    weights = [float(x) for x in args.weights.split(',')]
    
    print("Reading MMseqs2 results...")
    hits_df = read_mmseqs_optimized(args.mmseqs)
    print(f"  Loaded {len(hits_df)} hits")
    
    meta_df = pd.DataFrame()
    if args.metadata:
        print("Reading metadata...")
        meta_df = read_metadata_optimized(args.metadata)
        print(f"  Loaded {len(meta_df)} structure entries")
    
    pairs_df = pd.DataFrame()
    if args.pairs:
        print("Reading chain pairs...")
        pairs_df = pd.read_csv(args.pairs, sep='\t')
        print(f"  Loaded {len(pairs_df)} chain pairs")
    
    # Compute scores
    results_df = compute_scores_optimized(
        hits_df, meta_df, weights, 
        pair_bonus=args.pair_bonus,
        pairs_df=pairs_df if not pairs_df.empty else None,
        topk=args.topk
    )
    
    # Write output
    print(f"Writing {len(results_df)} ranked results to {args.out}...")
    output_cols = ['query', 'target', 'rank', 'score', 'evalue', 'bits', 
                   'pident', 'qcov', 'tcov', 'quality_score', 'pair_bonus']
    
    # Ensure all columns exist
    for col in output_cols:
        if col not in results_df.columns:
            if col in ['quality_score', 'pair_bonus']:
                results_df[col] = 0.0
            elif col == 'rank':
                results_df[col] = 1
    
    results_df[output_cols].to_csv(args.out, sep='\t', index=False, float_format='%.6f')
    
    print("✓ Done!")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())