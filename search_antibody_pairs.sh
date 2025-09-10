#!/bin/bash

# Create organized output structure
mkdir -p output/databases
mkdir -p output/results
mkdir -p output/metadata

echo "Starting antibody heavy+light chain pair search with RCSB-like relevance scoring..."

# Search heavy chains
# Output: output/databases/heavy_db*, output/results/heavy_results*, output/results/heavy_results.tsv
echo "Creating heavy chain database..."
./build/src/mmseqs createdb antibody_heavy_sequences.fasta output/databases/heavy_db

echo "Searching heavy chains against PDB..."
./build/src/mmseqs search output/databases/heavy_db MMSEQ2-DB/data/pdbdb output/databases/heavy_results /tmp --max-seqs 20000 -s 7.5

echo "Converting heavy chain results..."
./build/src/mmseqs convertalis output/databases/heavy_db MMSEQ2-DB/data/pdbdb output/databases/heavy_results output/results/heavy_results.tsv

# Search light chains
# Output: output/databases/light_db*, output/results/light_results*, output/results/light_results.tsv
echo "Creating light chain database..."
./build/src/mmseqs createdb antibody_light_sequences.fasta output/databases/light_db

echo "Searching light chains against PDB..."
./build/src/mmseqs search output/databases/light_db MMSEQ2-DB/data/pdbdb output/databases/light_results /tmp --max-seqs 20000 -s 7.5

echo "Converting light chain results..."
./build/src/mmseqs convertalis output/databases/light_db MMSEQ2-DB/data/pdbdb output/databases/light_results output/results/light_results.tsv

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

echo "Pipeline complete! Results are in output/"
echo "  - Ranked results (clean): output/results/ranked_results_clean.tsv"
echo "  - Ranked results (original): output/results/ranked_results.tsv"
echo "  - Complete antibodies: output/results/antibodies_with_pairs.txt"
echo "  - Ranking comparison: output/results/ranking_comparison.txt"