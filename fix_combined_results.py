#!/usr/bin/env python3
import pandas as pd
import argparse

parser = argparse.ArgumentParser()
parser.add_argument('--input', required=True)
parser.add_argument('--output', required=True)
args = parser.parse_args()

df = pd.read_csv(args.input, sep='\t')

# Add coverage if missing
if 'qcov' not in df.columns and all(c in df.columns for c in ['qstart', 'qend', 'alnlen']):
    df['qcov'] = ((df['qend'] - df['qstart'] + 1) / df['alnlen'] * 100).fillna(0)
if 'tcov' not in df.columns and all(c in df.columns for c in ['tstart', 'tend', 'alnlen']):
    df['tcov'] = ((df['tend'] - df['tstart'] + 1) / df['alnlen'] * 100).fillna(0)

df.sort_values(['query', 'evalue'], inplace=True)
df.to_csv(args.output, sep='\t', index=False, float_format='%.2e')
print(f"Fixed {len(df)} results")
