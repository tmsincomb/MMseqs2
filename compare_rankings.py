#!/usr/bin/env python3
"""Compare raw MMseqs2 ranking vs RCSB-like relevance ranking"""

import csv
import argparse
import os
from collections import defaultdict

def compare_rankings(input_dir='.'):
    # Read ranked results
    ranked = defaultdict(list)
    ranked_path = os.path.join(input_dir, 'ranked_results.tsv')
    with open(ranked_path, 'r') as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            query = row['query'].replace('_H', '').replace('_L', '')
            ranked[query].append({
                'target': row['target'],
                'rank': int(row['rank']),
                'score': float(row['score']) if row['score'] != 'nan' else 0,
                'evalue': float(row['evalue']),
                'quality': float(row['quality']),
                'pair_bonus': float(row['pair_bonus'])
            })
    
    # Read original results for comparison
    original = defaultdict(list)
    fixed_path = os.path.join(input_dir, 'combined_results_fixed.tsv')
    with open(fixed_path, 'r') as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            query = row['query'].replace('_H', '').replace('_L', '')
            original[query].append({
                'target': row['target'],
                'evalue': float(row['evalue'])
            })
    
    # Sort original by E-value (best first)
    for query in original:
        original[query].sort(key=lambda x: x['evalue'])
    
    # Compare top 3 for first 5 queries
    print("Query: Raw MMseqs2 Top 3 → Metadata-Weighted Top 3")
    print("=" * 80)
    
    count = 0
    for query in sorted(ranked.keys())[:5]:
        if count >= 5:
            break
        
        # Get top 3 from each
        raw_top3 = [x['target'] for x in original[query][:3]]
        weighted_top3 = sorted(ranked[query], key=lambda x: x['rank'])[:3]
        
        print(f"\n{query}:")
        print("  Raw (E-value):")
        for i, target in enumerate(raw_top3, 1):
            print(f"    {i}. {target}")
        
        print("  Weighted (with metadata):")
        for hit in weighted_top3:
            bonus = " [+PAIR]" if hit['pair_bonus'] > 0 else ""
            quality = f" (Q={hit['quality']:.2f})" if hit['quality'] > 0 else ""
            print(f"    {hit['rank']}. {hit['target']}{quality}{bonus}")
        
        count += 1
    
    # Statistics
    print("\n" + "=" * 80)
    print("Statistics:")
    
    # Count how many queries got pair bonuses
    pair_bonus_queries = sum(1 for q in ranked.values() 
                            for h in q if h['pair_bonus'] > 0)
    
    # Count high-quality structures (quality > 0.5)
    high_quality = sum(1 for q in ranked.values() 
                      for h in q if h['quality'] > 0.5)
    
    total_hits = sum(len(v) for v in ranked.values())
    
    print(f"  Total hits: {total_hits}")
    print(f"  Hits with pair bonus: {pair_bonus_queries}")
    print(f"  High-quality structures (Q>0.5): {high_quality}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('--input-dir', default='.', help='Input directory with result files')
    args = parser.parse_args()
    compare_rankings(args.input_dir)