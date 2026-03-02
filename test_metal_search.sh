#!/bin/bash

# Test Metal GPU acceleration
echo "Testing MMseqs2 with Metal GPU acceleration..."

# Create test database with more sequences for meaningful test
echo "Creating test database..."
cat > test_sequences.fasta << 'EOF'
>seq1
MKFLILLFNILCLFPVLAADNHGVGPQGASGVDPITFDINSNQTGVPRGPGKDGRDGLPGPPGPP
>seq2
MNIFEMLRIDEGLRLKIYKDTEGYYTIGIGHLLTKSPSLNAAKSELDKAIGRNTNGVITKDEAEK
>seq3
MKVILLLFNILCLFPVLAADKHGVGPQGASGVDPITFDINSNQTGVPRGPGKDGRDGLPGPPGPA
>seq4
MNIFEMLRIDEGLRLKIYKDTEGYYTIGIGHLLTKSPSLNAAKSELDKAIGRNTNGVITKDEAER
>seq5
MKFLILLFNILCLFPVLAADNHGVGPQGASGVDPITFDINSNQTGVPRGPGKDGRDGLPGPPGPQ
EOF

./build/src/mmseqs createdb test_sequences.fasta testDB

# Search without GPU (CPU baseline)
echo ""
echo "Running CPU search (baseline)..."
time ./build/src/mmseqs search testDB testDB resultDB_cpu tmp_cpu -s 7.5 --threads 16

# Search with GPU enabled
echo ""
echo "Running search with Metal GPU (--gpu 1)..."
time ./build/src/mmseqs search testDB testDB resultDB_gpu tmp_gpu --gpu 1 -s 7.5 --threads 16

# Convert results for comparison
./build/src/mmseqs convertalis testDB testDB resultDB_cpu results_cpu.tsv
./build/src/mmseqs convertalis testDB testDB resultDB_gpu results_gpu.tsv

echo ""
echo "CPU Results:"
head -5 results_cpu.tsv

echo ""
echo "GPU Results:"
head -5 results_gpu.tsv

# Clean up
rm -rf testDB* resultDB* tmp* test_sequences.fasta results_*.tsv

echo ""
echo "Test complete!"