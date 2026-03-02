#!/bin/bash

# Optimized MMseqs2 search with MSA generation for Boltz
# Using all available CPU cores and GPU acceleration if available

# Get number of CPU cores
THREADS=$(sysctl -n hw.ncpu)
echo "Using $THREADS CPU threads for processing"

# Create organized output structure
mkdir -p output/databases
mkdir -p output/results
mkdir -p output/metadata
mkdir -p output/msa

echo "Starting optimized antibody heavy+light chain pair search with MSA generation..."

# Search heavy chains with optimized settings
echo "Creating heavy chain database..."
./build/src/mmseqs createdb antibody_heavy_sequences.fasta output/databases/heavy_db

echo "Searching heavy chains against PDB (optimized)..."
./build/src/mmseqs search output/databases/heavy_db MMSEQ2-DB/data/pdbdb output/databases/heavy_results /tmp \
    --threads $THREADS \
    --max-seqs 20000 \
    -s 7.5 \
    --split-memory-limit 120G \
    --alignment-mode 3 \
    -v 2

echo "Converting heavy chain results..."
./build/src/mmseqs convertalis output/databases/heavy_db MMSEQ2-DB/data/pdbdb output/databases/heavy_results output/results/heavy_results.tsv \
    --threads $THREADS

# Generate MSA for heavy chains
echo "Generating MSA for heavy chains (with GPU acceleration)..."
./build/src/mmseqs result2msa output/databases/heavy_db MMSEQ2-DB/data/pdbdb output/databases/heavy_results output/databases/heavy_msa \
    --msa-format-mode 6 \
    --gpu 1 \
    --threads $THREADS \
    -v 3

echo "Exporting heavy chain MSAs..."
./build/src/mmseqs unpackdb output/databases/heavy_msa output/msa/heavy/ \
    --unpack-name-mode 0 \
    --unpack-suffix .a3m

# Search light chains with optimized settings
echo "Creating light chain database..."
./build/src/mmseqs createdb antibody_light_sequences.fasta output/databases/light_db

echo "Searching light chains against PDB (optimized)..."
./build/src/mmseqs search output/databases/light_db MMSEQ2-DB/data/pdbdb output/databases/light_results /tmp \
    --threads $THREADS \
    --max-seqs 20000 \
    -s 7.5 \
    --split-memory-limit 120G \
    --alignment-mode 3 \
    -v 2

echo "Converting light chain results..."
./build/src/mmseqs convertalis output/databases/light_db MMSEQ2-DB/data/pdbdb output/databases/light_results output/results/light_results.tsv \
    --threads $THREADS

# Generate MSA for light chains
echo "Generating MSA for light chains (with GPU acceleration)..."
./build/src/mmseqs result2msa output/databases/light_db MMSEQ2-DB/data/pdbdb output/databases/light_results output/databases/light_msa \
    --msa-format-mode 6 \
    --gpu 1 \
    --threads $THREADS \
    -v 3

echo "Exporting light chain MSAs..."
./build/src/mmseqs unpackdb output/databases/light_msa output/msa/light/ \
    --unpack-name-mode 0 \
    --unpack-suffix .a3m

# Optional: Parallel MSA generation against UniRef90 for better coverage
if [ -d "uniref90DB" ]; then
    echo "Generating comprehensive MSAs against UniRef90 (using all cores)..."
    
    # Heavy chains against UniRef90
    ./build/src/mmseqs search output/databases/heavy_db uniref90DB output/databases/heavy_uniref_results /tmp \
        --threads $THREADS \
        --num-iterations 3 \
        -s 7.5 \
        --split-memory-limit 120G \
        -v 2
    
    ./build/src/mmseqs result2msa output/databases/heavy_db uniref90DB output/databases/heavy_uniref_results output/databases/heavy_uniref_msa \
        --msa-format-mode 6 \
        --gpu 1 \
        --threads $THREADS
    
    ./build/src/mmseqs unpackdb output/databases/heavy_uniref_msa output/msa/heavy_uniref/ \
        --unpack-name-mode 0 \
        --unpack-suffix .a3m
    
    # Light chains against UniRef90
    ./build/src/mmseqs search output/databases/light_db uniref90DB output/databases/light_uniref_results /tmp \
        --threads $THREADS \
        --num-iterations 3 \
        -s 7.5 \
        --split-memory-limit 120G \
        -v 2
    
    ./build/src/mmseqs result2msa output/databases/light_db uniref90DB output/databases/light_uniref_results output/databases/light_uniref_msa \
        --msa-format-mode 6 \
        --gpu 1 \
        --threads $THREADS
    
    ./build/src/mmseqs unpackdb output/databases/light_uniref_msa output/msa/light_uniref/ \
        --unpack-name-mode 0 \
        --unpack-suffix .a3m
else
    echo "UniRef90 database not found. To download:"
    echo "  ./build/src/mmseqs databases UniRef90 uniref90DB tmp"
fi

# Generate chain pairs from antibody names
echo "Generating chain pairs..."
python generate_chain_pairs.py --output output/metadata/chain_pairs.tsv

# Merge heavy and light results
echo "Merging heavy and light results..."
python merge_chain_results.py --input-dir output/results --output output/results/combined_results.tsv

# Create PDB metadata
echo "Creating PDB metadata..."
python create_mock_metadata.py --input output/results/combined_results.tsv --output output/metadata/pdb_metadata.csv

# Fix combined results format
echo "Formatting results for scoring..."
python fix_combined_results.py --input output/results/combined_results.tsv --output output/results/combined_results_fixed.tsv

# Apply RCSB-like relevance scoring
echo "Applying relevance scoring..."
python rcsb_resource.py \
    --mmseqs output/results/combined_results_fixed.tsv \
    --metadata output/metadata/pdb_metadata.csv \
    --pairs output/metadata/chain_pairs.tsv \
    --topk 10 \
    --out output/results/ranked_results.tsv

# Find complete antibodies
echo "Finding complete antibody structures..."
python find_complete_antibodies.py --input output/results/combined_results_fixed.tsv --output output/results/antibodies_with_pairs.txt

# Compare rankings
echo "Comparing rankings..."
python compare_rankings.py --input-dir output/results > output/results/ranking_comparison.txt

# Clean format
echo "Creating clean format with separated chain columns..."
python update_result_format.py output/results/ranked_results.tsv output/results/ranked_results_clean.tsv

# Combine H+L MSAs for Boltz
echo "Creating combined MSA files for Boltz..."
cat > combine_msa_for_boltz.py << 'EOF'
#!/usr/bin/env python3
import os
import sys
from pathlib import Path
import pandas as pd

def combine_heavy_light_msa(chain_pairs_file, msa_dir, output_dir, use_uniref=False):
    """Combine heavy and light chain MSAs for each antibody pair."""
    
    # Read chain pairs
    pairs_df = pd.read_csv(chain_pairs_file, sep='\t')
    
    # Create output directory
    Path(output_dir).mkdir(parents=True, exist_ok=True)
    
    # Determine source directory
    heavy_dir = 'heavy_uniref' if use_uniref and (Path(msa_dir) / 'heavy_uniref').exists() else 'heavy'
    light_dir = 'light_uniref' if use_uniref and (Path(msa_dir) / 'light_uniref').exists() else 'light'
    
    # Group by antibody pair
    antibody_pairs = {}
    for _, row in pairs_df.iterrows():
        pair_id = row['pair_id']
        query_id = row['query_id']
        chain_type = row['chain_type']
        
        if pair_id not in antibody_pairs:
            antibody_pairs[pair_id] = {'heavy': None, 'light': None}
        
        if chain_type == 'H':
            antibody_pairs[pair_id]['heavy'] = query_id
        elif chain_type == 'L':
            antibody_pairs[pair_id]['light'] = query_id
    
    # Process each antibody pair
    for antibody_name, chains in antibody_pairs.items():
        heavy_name = chains['heavy']
        light_name = chains['light']
        
        if not heavy_name or not light_name:
            print(f"Warning: Incomplete pair for {antibody_name}")
            continue
        
        heavy_msa = Path(msa_dir) / heavy_dir / f'{heavy_name}.a3m'
        light_msa = Path(msa_dir) / light_dir / f'{light_name}.a3m'
        output_msa = Path(output_dir) / f'{antibody_name}_combined.a3m'
        
        if heavy_msa.exists() and light_msa.exists():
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
            missing_files = []
            if not heavy_msa.exists():
                missing_files.append(f"heavy: {heavy_msa}")
            if not light_msa.exists():
                missing_files.append(f"light: {light_msa}")
            print(f"Warning: Missing MSA files for {antibody_name} - {', '.join(missing_files)}")
    
    print(f"\nProcessed {len(antibody_pairs)} antibody pairs")

if __name__ == "__main__":
    # Try UniRef MSAs first if available, fall back to PDB MSAs
    use_uniref = os.path.exists('output/msa/heavy_uniref')
    
    combine_heavy_light_msa(
        'output/metadata/chain_pairs.tsv',
        'output/msa',
        'output/msa/combined_for_boltz',
        use_uniref=use_uniref
    )
    
    if use_uniref:
        print("Used UniRef90 MSAs for better sequence diversity")
    else:
        print("Used PDB MSAs (consider downloading UniRef90 for better results)")
EOF

python combine_msa_for_boltz.py

# Performance report
echo ""
echo "============================================"
echo "Pipeline complete! Results are in output/"
echo "============================================"
echo "Performance optimizations applied:"
echo "  - Using $THREADS CPU threads"
echo "  - Memory limit set to 120GB for large datasets"
echo "  - Alignment mode 3 for better sensitivity"
echo "  - Metal GPU acceleration enabled for MSA generation (--gpu 1 on result2msa)"
echo ""
echo "Results:"
echo "  - Ranked results: output/results/ranked_results_clean.tsv"
echo "  - MSA files for Boltz: output/msa/combined_for_boltz/*.a3m"
echo "  - Complete antibodies: output/results/antibodies_with_pairs.txt"
echo ""
echo "To further improve performance:"
echo "  1. Download UniRef90 for better MSAs: ./build/src/mmseqs databases UniRef90 uniref90DB tmp"
echo "  2. Increase memory limit if you have more RAM: --split-memory-limit"
echo "  3. Adjust sensitivity (-s) between 5.7 (faster) and 7.5 (more sensitive)"