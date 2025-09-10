#!/bin/bash

# Simple single sequence file search against PDB database
# Usage: ./search_sequences.sh <input_sequences.fasta> <max_results>
# Default: searches antigen_sequences.fasta with max 10 results per query

INPUT_FASTA=${1:-antigen_sequences.fasta}
MAX_RESULTS=${2:-10}
OUTPUT_NAME=$(basename "$INPUT_FASTA" .fasta)

# Create organized output structure (matching search_antibody_pairs.sh organization)
mkdir -p output/databases
mkdir -p output/results
mkdir -p output/metadata

echo "Starting single sequence search against PDB database..."
echo "Input: $INPUT_FASTA ($(grep -c '^>' "$INPUT_FASTA") sequences)"
echo "Max results per query: $MAX_RESULTS"
echo ""

# Create database from input sequences
# Output: output/databases/${OUTPUT_NAME}_query_db*
echo "Creating sequence database..."
./build/src/mmseqs createdb "$INPUT_FASTA" "output/databases/${OUTPUT_NAME}_query_db"

# Search against PDB database
# Output: output/databases/${OUTPUT_NAME}_result_db*
echo "Searching against PDB..."
./build/src/mmseqs search "output/databases/${OUTPUT_NAME}_query_db" MMSEQ2-DB/data/pdbdb "output/databases/${OUTPUT_NAME}_result_db" /tmp --max-seqs $MAX_RESULTS -s 7.5

# Convert to TSV format with PDB codes
# Output: output/results/${OUTPUT_NAME}_raw.tsv
echo "Converting results to TSV..."
./build/src/mmseqs convertalis "output/databases/${OUTPUT_NAME}_query_db" MMSEQ2-DB/data/pdbdb "output/databases/${OUTPUT_NAME}_result_db" "output/results/${OUTPUT_NAME}_raw.tsv" --format-output "query,target,evalue,pident,alnlen,qstart,qend,tstart,tend"

# Extract PDB codes with links
# Output: output/results/${OUTPUT_NAME}_with_links.tsv
echo "Extracting PDB codes and adding links..."
python extract_pdb_results.py "output/results/${OUTPUT_NAME}_raw.tsv" "output/results/${OUTPUT_NAME}_with_links.tsv"

# Create clean format with separated chain columns
# Output: output/results/${OUTPUT_NAME}_final.tsv
echo "Creating clean format with separated chain columns..."
python update_result_format.py "output/results/${OUTPUT_NAME}_with_links.tsv" "output/results/${OUTPUT_NAME}_final.tsv"

echo ""
echo "Pipeline complete! Results are in output/"
echo "  - Final results: output/results/${OUTPUT_NAME}_final.tsv"
echo "  - With PDB links: output/results/${OUTPUT_NAME}_with_links.tsv"
echo "  - Raw MMseqs2: output/results/${OUTPUT_NAME}_raw.tsv"

# Clean up database files (optional - uncomment if desired)
# rm -f output/databases/${OUTPUT_NAME}_query_db* output/databases/${OUTPUT_NAME}_result_db*


# Method1 (also used for negative control)
1 antibody seq
1 antibody protein
+
1 antigen seq
1 antigen protein

# Method2
retrain normal + 25 + 8 + ect

# Method3
retrain mix batch (exhaustive permutation with reason) boost 1%

# Method4
retain normal with more interfaces than it normally should 






F1 score of slide?

rosseta, foldx, raw score

# 140K interfaces for og train ??


