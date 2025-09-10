#!/usr/bin/env python3
"""Generate chain pairing TSV from heavy and light sequence files with matching names"""

import argparse

def generate_pairs(output_path='chain_pairs.tsv'):
    # Extract sequence names from heavy chains
    names = []
    with open('antibody_heavy_sequences.fasta', 'r') as f:
        for line in f:
            if line.startswith('>'):
                name = line[1:].strip()
                names.append(name)
    
    # Write pairing file
    with open(output_path, 'w') as f:
        f.write("pair_id\tquery_id\tchain_type\n")
        for name in names:
            f.write(f"{name}\t{name}_H\tH\n")
            f.write(f"{name}\t{name}_L\tL\n")
    
    print(f"Generated {output_path} with {len(names)} antibody pairs")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', default='chain_pairs.tsv', help='Output file path')
    args = parser.parse_args()
    generate_pairs(args.output)