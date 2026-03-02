#!/bin/bash

# Create organized output structure
mkdir -p output/databases
mkdir -p output/results
mkdir -p output/metadata
mkdir -p output/msa  # New directory for MSA files

echo "Starting antibody heavy+light chain pair search with MSA generation for Boltz..."

# Search heavy chains
# Output: output/databases/heavy_db*, output/results/heavy_results*, output/results/heavy_results.tsv
echo "Creating heavy chain database..."
./build/src/mmseqs createdb antibody_heavy_sequences.fasta output/databases/heavy_db

echo "Searching heavy chains against PDB..."
./build/src/mmseqs search output/databases/heavy_db MMSEQ2-DB/data/pdbdb output/databases/heavy_results /tmp --max-seqs 20000 -s 7.5

echo "Converting heavy chain results..."
./build/src/mmseqs convertalis output/databases/heavy_db MMSEQ2-DB/data/pdbdb output/databases/heavy_results output/results/heavy_results.tsv

# Generate MSA for heavy chains
echo "Generating MSA for heavy chains..."
# For broader sequence coverage, search against UniRef90 or UniRef30
# Download UniRef if not available: mmseqs databases UniRef90 uniref90DB tmp
# Using PDB for now, but you may want to use UniRef for better MSA coverage
./build/src/mmseqs result2msa output/databases/heavy_db MMSEQ2-DB/data/pdbdb output/databases/heavy_results output/databases/heavy_msa \
    --msa-format-mode 6  # A3M format for Boltz/AlphaFold

# Export individual MSAs for each heavy chain sequence
echo "Exporting heavy chain MSAs..."
./build/src/mmseqs unpackdb output/databases/heavy_msa output/msa/heavy/ \
    --unpack-name-mode 0 \
    --unpack-suffix .a3m

# Search light chains
# Output: output/databases/light_db*, output/results/light_results*, output/results/light_results.tsv
echo "Creating light chain database..."
./build/src/mmseqs createdb antibody_light_sequences.fasta output/databases/light_db

echo "Searching light chains against PDB..."
./build/src/mmseqs search output/databases/light_db MMSEQ2-DB/data/pdbdb output/databases/light_results /tmp --max-seqs 20000 -s 7.5

echo "Converting light chain results..."
./build/src/mmseqs convertalis output/databases/light_db MMSEQ2-DB/data/pdbdb output/databases/light_results output/results/light_results.tsv

# Generate MSA for light chains
echo "Generating MSA for light chains..."
./build/src/mmseqs result2msa output/databases/light_db MMSEQ2-DB/data/pdbdb output/databases/light_results output/databases/light_msa \
    --msa-format-mode 6  # A3M format for Boltz/AlphaFold

# Export individual MSAs for each light chain sequence
echo "Exporting light chain MSAs..."
./build/src/mmseqs unpackdb output/databases/light_msa output/msa/light/ \
    --unpack-name-mode 0 \
    --unpack-suffix .a3m

# Optional: Generate MSAs against UniRef for better coverage
# Uncomment if you have UniRef90 database downloaded
# echo "Generating comprehensive MSAs against UniRef90..."
# ./build/src/mmseqs search output/databases/heavy_db uniref90DB output/databases/heavy_uniref_results /tmp --num-iterations 3 -s 7.5
# ./build/src/mmseqs result2msa output/databases/heavy_db uniref90DB output/databases/heavy_uniref_results output/databases/heavy_uniref_msa --msa-format-mode 6
# ./build/src/mmseqs unpackdb output/databases/heavy_uniref_msa output/msa/heavy_uniref/ --unpack-name-mode 0 --unpack-suffix .a3m
# 
# ./build/src/mmseqs search output/databases/light_db uniref90DB output/databases/light_uniref_results /tmp --num-iterations 3 -s 7.5
# ./build/src/mmseqs result2msa output/databases/light_db uniref90DB output/databases/light_uniref_results output/databases/light_uniref_msa --msa-format-mode 6
# ./build/src/mmseqs unpackdb output/databases/light_uniref_msa output/msa/light_uniref/ --unpack-name-mode 0 --unpack-suffix .a3m

# Generate chain pairs from antibody names
# Output: output/metadata/chain_pairs.tsv
echo "Generating chain pairs..."
python generate_chain_pairs.py --output output/metadata/chain_pairs.tsv

# Merge heavy and light results with chain type markers
# Output: output/results/combined_results.tsv
echo "Merging heavy and light results..."
python merge_chain_results.py --input-dir output/results --output output/results/combined_results.tsv

# Create PDB metadata (mock for demo - replace with fetch_pdb_metadata.py for real RCSB data)
# Output: output/metadata/pdb_metadata.csv
echo "Creating PDB metadata..."
python create_mock_metadata.py --input output/results/combined_results.tsv --output output/metadata/pdb_metadata.csv

# Fix combined results format for scoring
# Output: output/results/combined_results_fixed.tsv
echo "Formatting results for scoring..."
python fix_combined_results.py --input output/results/combined_results.tsv --output output/results/combined_results_fixed.tsv

# Apply RCSB-like relevance scoring with metadata and pair bonuses
# Output: output/results/ranked_results.tsv
echo "Applying relevance scoring..."
python rcsb_resource.py \
    --mmseqs output/results/combined_results_fixed.tsv \
    --metadata output/metadata/pdb_metadata.csv \
    --pairs output/metadata/chain_pairs.tsv \
    --topk 10 \
    --out output/results/ranked_results.tsv

# Find antibodies with complete H+L structures in same PDB
# Output: output/results/antibodies_with_pairs.txt
echo "Finding complete antibody structures..."
python find_complete_antibodies.py --input output/results/combined_results_fixed.tsv --output output/results/antibodies_with_pairs.txt

# Compare raw MMseqs2 ranking vs metadata-weighted ranking
# Output: output/results/ranking_comparison.txt
echo "Comparing rankings..."
python compare_rankings.py --input-dir output/results > output/results/ranking_comparison.txt

# Clean up result format with separated chain columns
# Output: output/results/ranked_results_clean.tsv
echo "Creating clean format with separated chain columns..."
python update_result_format.py output/results/ranked_results.tsv output/results/ranked_results_clean.tsv

# Create a Python script to combine H+L MSAs for Boltz input
echo "Creating combined MSA files for Boltz..."
cat > combine_msa_for_boltz.py << 'EOF'
#!/usr/bin/env python3
import os
import sys
from pathlib import Path
import pandas as pd

def combine_heavy_light_msa(chain_pairs_file, msa_dir, output_dir):
    """Combine heavy and light chain MSAs for each antibody pair."""
    
    # Read chain pairs
    pairs_df = pd.read_csv(chain_pairs_file, sep='\t')
    
    # Create output directory
    Path(output_dir).mkdir(parents=True, exist_ok=True)
    
    for _, row in pairs_df.iterrows():
        antibody_name = row['antibody_name']
        heavy_name = row['heavy_chain']
        light_name = row['light_chain']
        
        heavy_msa = Path(msa_dir) / 'heavy' / f'{heavy_name}.a3m'
        light_msa = Path(msa_dir) / 'light' / f'{light_name}.a3m'
        output_msa = Path(output_dir) / f'{antibody_name}_combined.a3m'
        
        if heavy_msa.exists() and light_msa.exists():
            # Combine MSAs (you may need to adjust based on Boltz requirements)
            with open(output_msa, 'w') as out:
                # Write heavy chain MSA
                with open(heavy_msa, 'r') as h:
                    out.write(f"# Heavy chain MSA for {antibody_name}\n")
                    out.write(h.read())
                
                # Write light chain MSA
                with open(light_msa, 'r') as l:
                    out.write(f"\n# Light chain MSA for {antibody_name}\n")
                    out.write(l.read())
            
            print(f"Created combined MSA for {antibody_name}")
        else:
            print(f"Warning: Missing MSA files for {antibody_name}")

if __name__ == "__main__":
    combine_heavy_light_msa(
        'output/metadata/chain_pairs.tsv',
        'output/msa',
        'output/msa/combined_for_boltz'
    )
EOF

python combine_msa_for_boltz.py

echo "Pipeline complete! Results are in output/"
echo "  - Ranked results (clean): output/results/ranked_results_clean.tsv"
echo "  - Ranked results (original): output/results/ranked_results.tsv"
echo "  - Complete antibodies: output/results/antibodies_with_pairs.txt"
echo "  - Ranking comparison: output/results/ranking_comparison.txt"
echo "  - MSA files for heavy chains: output/msa/heavy/*.a3m"
echo "  - MSA files for light chains: output/msa/light/*.a3m"
echo "  - Combined MSA files for Boltz: output/msa/combined_for_boltz/*.a3m"