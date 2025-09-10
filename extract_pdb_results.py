#!/usr/bin/env python3
"""
Extract MMseqs2 results with PDB codes and descriptions
"""

import sys
import csv

def parse_mmseqs_output(input_file, output_file):
    """Parse MMseqs2 output and add PDB information"""
    
    with open(input_file, 'r') as infile, open(output_file, 'w') as outfile:
        reader = csv.reader(infile, delimiter='\t')
        
        # Check if first line is header
        first_line = next(reader)
        if first_line[0].lower() == 'query':
            # It's a header, write new header
            outfile.write("query\ttarget\tpdb_id\tchain\tevalue\tpident\talnlen\tqstart\tqend\ttstart\ttend\tpdb_url\n")
        else:
            # No header, write header and process first line
            outfile.write("query\ttarget\tpdb_id\tchain\tevalue\tpident\talnlen\tqstart\tqend\ttstart\ttend\tpdb_url\n")
            # Process the first line
            if len(first_line) >= 5:
                target = first_line[1]
                if '_' in target:
                    pdb_id, chain = target.rsplit('_', 1)
                else:
                    pdb_id = target[:4] if len(target) >= 4 else target
                    chain = target[4:] if len(target) > 4 else ''
                pdb_url = f"https://www.rcsb.org/structure/{pdb_id}"
                
                # Write row with all available fields
                row_data = first_line[:2] + [pdb_id, chain] + first_line[2:] + [pdb_url]
                outfile.write('\t'.join(str(x) for x in row_data) + '\n')
        
        # Process remaining lines
        for row in reader:
            if len(row) < 5:
                continue
                
            target = row[1]
            
            # Extract PDB ID and chain from target
            if '_' in target:
                pdb_id, chain = target.rsplit('_', 1)
            else:
                pdb_id = target[:4] if len(target) >= 4 else target
                chain = target[4:] if len(target) > 4 else ''
            
            # Create RCSB PDB URL
            pdb_url = f"https://www.rcsb.org/structure/{pdb_id}"
            
            # Write row with all available fields
            row_data = row[:2] + [pdb_id, chain] + row[2:] + [pdb_url]
            outfile.write('\t'.join(str(x) for x in row_data) + '\n')
    
    print(f"Results with PDB codes saved to {output_file}")

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python extract_pdb_results.py <input_file> <output_file>")
        print("Example: python extract_pdb_results.py test_with_pdb.tsv results_with_pdb_links.tsv")
        sys.exit(1)
    
    parse_mmseqs_output(sys.argv[1], sys.argv[2])