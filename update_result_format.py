#!/usr/bin/env python3
import pandas as pd
import sys

df = pd.read_csv(sys.argv[1], sep='\t')
df['antibody_name'] = df['query'].str.replace(r'_[HL]$', '', regex=True)
df['query_chain'] = df['query'].str.extract(r'_([HL])$')[0].fillna('')

priority_cols = ['antibody_name', 'query', 'query_chain', 'target', 'rank', 'score']
other_cols = [c for c in df.columns if c not in priority_cols]
final_cols = [c for c in priority_cols if c in df.columns] + other_cols

df[final_cols].to_csv(sys.argv[2], sep='\t', index=False, float_format='%.6f')
print(f"Cleaned {len(df)} results")
