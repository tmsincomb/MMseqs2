#!/usr/bin/env python3
import pandas as pd
from pathlib import Path

input_dir = Path('output/results')
files = ['combined_results.tsv', 'ranked_results.tsv']

print("Ranking Comparison:")
for f in files:
    if (input_dir / f).exists():
        df = pd.read_csv(input_dir / f, sep='\t', nrows=100)
        print(f"\n{f}: {len(df)} records")
        if 'score' in df.columns:
            print(f"  Score range: {df['score'].min():.4f} - {df['score'].max():.4f}")
