#!/usr/bin/env python3
"""Fetch PDB metadata for structures found in search results"""

import csv
import json
import time
from urllib import request, error
from collections import defaultdict

def extract_pdb_ids():
    """Extract unique PDB IDs from combined results"""
    pdb_ids = set()
    with open('combined_results.tsv', 'r') as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            target = row.get('target', '')
            if '_' in target:
                pdb_id = target.split('_')[0].upper()
                if len(pdb_id) == 4:
                    pdb_ids.add(pdb_id)
    return sorted(pdb_ids)

def fetch_metadata_batch(pdb_ids, batch_size=100):
    """Fetch metadata from RCSB in batches"""
    metadata = {}
    
    for i in range(0, len(pdb_ids), batch_size):
        batch = pdb_ids[i:i+batch_size]
        ids_str = ','.join(batch)
        
        # RCSB GraphQL query for basic metadata
        query = {
            "query": """
            query($ids: [String!]!) {
                entries(entry_ids: $ids) {
                    rcsb_id
                    exptl {
                        method
                        resolution
                    }
                    rcsb_accession_info {
                        initial_release_date
                    }
                    struct_keywords {
                        pdbx_keywords
                    }
                }
            }
            """,
            "variables": {"ids": batch}
        }
        
        url = "https://data.rcsb.org/graphql"
        headers = {'Content-Type': 'application/json'}
        
        try:
            req = request.Request(url, 
                                data=json.dumps(query).encode('utf-8'),
                                headers=headers)
            with request.urlopen(req, timeout=30) as response:
                data = json.loads(response.read())
                
                for entry in data.get('data', {}).get('entries', []):
                    pdb_id = entry.get('rcsb_id', '').upper()
                    
                    # Extract experimental method and resolution
                    method = None
                    resolution = None
                    if entry.get('exptl'):
                        exptl = entry['exptl'][0] if isinstance(entry['exptl'], list) else entry['exptl']
                        method = exptl.get('method')
                        resolution = exptl.get('resolution')
                    
                    # Extract release date
                    release_date = None
                    if entry.get('rcsb_accession_info'):
                        release_date = entry['rcsb_accession_info'].get('initial_release_date')
                    
                    # Check for antibody keywords
                    antibody_flag = 0
                    if entry.get('struct_keywords'):
                        keywords = entry['struct_keywords'].get('pdbx_keywords', '').lower()
                        if any(kw in keywords for kw in ['antibody', 'immunoglobulin', 'fab', 'igg']):
                            antibody_flag = 1
                    
                    metadata[pdb_id] = {
                        'entry_id': pdb_id,
                        'method': method,
                        'resolution': resolution if resolution else '',
                        'release_date': release_date.split('T')[0] if release_date else '',
                        'antibody_flag': antibody_flag
                    }
            
            print(f"Fetched metadata for {len(batch)} PDB entries ({i+1}-{min(i+batch_size, len(pdb_ids))} of {len(pdb_ids)})")
            time.sleep(0.5)  # Be nice to the server
            
        except Exception as e:
            print(f"Error fetching batch {i//batch_size}: {e}")
            continue
    
    return metadata

def save_metadata(metadata):
    """Save metadata to CSV"""
    with open('pdb_metadata.csv', 'w', newline='') as f:
        fieldnames = ['entry_id', 'method', 'resolution', 'release_date', 'antibody_flag']
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        
        for pdb_id in sorted(metadata.keys()):
            writer.writerow(metadata[pdb_id])
    
    print(f"Saved metadata for {len(metadata)} PDB entries to pdb_metadata.csv")

def main():
    print("Extracting unique PDB IDs...")
    pdb_ids = extract_pdb_ids()
    print(f"Found {len(pdb_ids)} unique PDB entries")
    
    if len(pdb_ids) > 500:
        print(f"Limiting to first 500 PDB entries for demo")
        pdb_ids = pdb_ids[:500]
    
    print("\nFetching metadata from RCSB...")
    metadata = fetch_metadata_batch(pdb_ids)
    
    save_metadata(metadata)
    
    # Show some statistics
    antibody_count = sum(1 for m in metadata.values() if m['antibody_flag'])
    xray_count = sum(1 for m in metadata.values() if m['method'] and 'X-RAY' in m['method'].upper())
    em_count = sum(1 for m in metadata.values() if m['method'] and 'ELECTRON' in m['method'].upper())
    
    print(f"\nStatistics:")
    print(f"  Antibody structures: {antibody_count}")
    print(f"  X-ray structures: {xray_count}")
    print(f"  EM structures: {em_count}")

if __name__ == "__main__":
    main()