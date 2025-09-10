#!/usr/bin/env python3
"""Create mock PDB metadata for demonstration"""

import csv
import random
import argparse
from datetime import datetime, timedelta

def create_mock_metadata(input_path='combined_results.tsv', output_path='pdb_metadata.csv'):
    """Create realistic mock metadata for PDB entries"""
    
    # Extract unique PDB IDs
    pdb_ids = set()
    with open(input_path, 'r') as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            target = row.get('target', '')
            if '_' in target:
                pdb_id = target.split('_')[0].upper()
                if len(pdb_id) == 4:
                    pdb_ids.add(pdb_id)
    
    # Generate mock metadata
    methods = ['X-RAY DIFFRACTION'] * 70 + ['ELECTRON MICROSCOPY'] * 20 + ['SOLUTION NMR'] * 10
    
    metadata = []
    for pdb_id in sorted(pdb_ids)[:500]:  # Limit to 500 for demo
        # Random method
        method = random.choice(methods)
        
        # Resolution based on method
        if 'X-RAY' in method:
            resolution = round(random.uniform(1.2, 3.5), 2)
        elif 'ELECTRON' in method:
            resolution = round(random.uniform(2.5, 4.5), 2)
        else:
            resolution = ''  # NMR doesn't have resolution
        
        # Random release date (last 10 years)
        days_ago = random.randint(0, 3650)
        release_date = (datetime.now() - timedelta(days=days_ago)).strftime('%Y-%m-%d')
        
        # Antibody flag - higher chance for certain PDB codes
        antibody_flag = 1 if (pdb_id.startswith(('5', '6', '7', '8', '9')) and random.random() > 0.3) else 0
        
        metadata.append({
            'entry_id': pdb_id,
            'method': method,
            'resolution': resolution,
            'release_date': release_date,
            'antibody_flag': antibody_flag
        })
    
    # Save to CSV
    with open(output_path, 'w', newline='') as f:
        fieldnames = ['entry_id', 'method', 'resolution', 'release_date', 'antibody_flag']
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(metadata)
    
    # Statistics
    antibody_count = sum(1 for m in metadata if m['antibody_flag'])
    xray_count = sum(1 for m in metadata if 'X-RAY' in m['method'])
    em_count = sum(1 for m in metadata if 'ELECTRON' in m['method'])
    
    print(f"Created mock metadata for {len(metadata)} PDB entries in {output_path}")
    print(f"  Antibody structures: {antibody_count}")
    print(f"  X-ray structures: {xray_count}")
    print(f"  EM structures: {em_count}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', default='combined_results.tsv', help='Input combined results file')
    parser.add_argument('--output', default='pdb_metadata.csv', help='Output metadata file')
    args = parser.parse_args()
    create_mock_metadata(args.input, args.output)