#!/usr/bin/env python3
"""Update result format to separate base names from chain identifiers"""

import csv
import argparse

def update_format(input_path, output_path):
    """Split query and target names into base + chain columns"""
    
    with open(input_path, 'r') as infile, open(output_path, 'w') as outfile:
        reader = csv.DictReader(infile, delimiter='\t')
        
        # Create new fieldnames with separated chain columns
        new_fieldnames = ['query_base', 'query_chain', 'target_base', 'target_chain'] + \
                        [f for f in reader.fieldnames if f not in ['query', 'target']] 
        
        writer = csv.DictWriter(outfile, fieldnames=new_fieldnames, delimiter='\t')
        writer.writeheader()
        
        for row in reader:
            # Parse query name
            query = row['query']
            if '_' in query:
                # For antibodies: "mAb100_H" -> base="mAb100", chain="H"
                parts = query.rsplit('_', 1)
                query_base = parts[0]
                query_chain = parts[1] if len(parts) > 1 else ''
            else:
                query_base = query
                query_chain = ''
            
            # Parse target name  
            target = row['target']
            if '_' in target:
                # For PDB: "5FHC_A" -> base="5FHC", chain="A"
                parts = target.split('_', 1)
                target_base = parts[0]
                target_chain = parts[1] if len(parts) > 1 else ''
            else:
                target_base = target
                target_chain = ''
            
            # Build new row
            new_row = {
                'query_base': query_base,
                'query_chain': query_chain,
                'target_base': target_base,
                'target_chain': target_chain
            }
            
            # Add remaining fields
            for field in reader.fieldnames:
                if field not in ['query', 'target']:
                    new_row[field] = row.get(field, '')
            
            writer.writerow(new_row)
    
    print(f"Updated format saved to {output_path}")
    print("New columns: query_base, query_chain, target_base, target_chain")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Split chain identifiers into separate columns")
    parser.add_argument('input', help='Input TSV file')
    parser.add_argument('output', help='Output TSV file')
    args = parser.parse_args()
    
    update_format(args.input, args.output)