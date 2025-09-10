#include <iostream>
#include <vector>
#include <cstring>
#include <random>
#include <chrono>
#include <iomanip>
#include <thread>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <unordered_map>

#ifdef __APPLE__
#include "MetalMarv.h"
#endif

// FASTA sequence reader
class FASTAReader {
public:
    struct Sequence {
        std::string name;
        std::string seq;
    };
    
    static std::vector<Sequence> readFASTA(const std::string& filename) {
        std::vector<Sequence> sequences;
        std::ifstream file(filename);
        
        if (!file.is_open()) {
            std::cerr << "Error: Could not open file " << filename << std::endl;
            return sequences;
        }
        
        std::string line;
        Sequence current;
        bool inSequence = false;
        
        while (std::getline(file, line)) {
            if (line.empty()) continue;
            
            if (line[0] == '>') {
                if (inSequence && !current.seq.empty()) {
                    sequences.push_back(current);
                }
                current.name = line.substr(1);
                current.seq.clear();
                inSequence = true;
            } else if (inSequence) {
                current.seq += line;
            }
        }
        
        if (inSequence && !current.seq.empty()) {
            sequences.push_back(current);
        }
        
        file.close();
        return sequences;
    }
};

// Amino acid converter
class AminoAcidConverter {
private:
    static constexpr int ALPHABET_SIZE = 21;
    std::unordered_map<char, int> aa_to_int;
    
public:
    AminoAcidConverter() {
        // Standard amino acid to integer mapping
        const char* aa_order = "ARNDCQEGHILKMFPSTWYV";
        for (int i = 0; i < 20; i++) {
            aa_to_int[aa_order[i]] = i;
        }
        // Map unknown/special characters to 20
        aa_to_int['X'] = 20;
        aa_to_int['B'] = 20;
        aa_to_int['Z'] = 20;
        aa_to_int['J'] = 20;
        aa_to_int['*'] = 20;
    }
    
    std::vector<char> convertSequence(const std::string& seq) {
        std::vector<char> result;
        result.reserve(seq.length());
        
        for (char c : seq) {
            char upper = std::toupper(c);
            auto it = aa_to_int.find(upper);
            if (it != aa_to_int.end()) {
                result.push_back(it->second);
            } else {
                result.push_back(20); // Unknown amino acid
            }
        }
        
        return result;
    }
    
    // Generate BLOSUM62-like PSSM for a sequence
    std::vector<int8_t> generatePSSM(const std::string& seq) {
        std::vector<int8_t> pssm(ALPHABET_SIZE * seq.length());
        
        // Simplified BLOSUM62-like scoring
        // Diagonal (matches) get positive scores, mismatches get negative
        for (size_t pos = 0; pos < seq.length(); pos++) {
            char aa = std::toupper(seq[pos]);
            int aa_idx = aa_to_int.count(aa) ? aa_to_int[aa] : 20;
            
            for (int target = 0; target < ALPHABET_SIZE; target++) {
                int idx = target * seq.length() + pos;
                
                if (target == aa_idx) {
                    pssm[idx] = 4; // Match bonus
                } else if (target == 20 || aa_idx == 20) {
                    pssm[idx] = -1; // Unknown AA
                } else {
                    // Simple similarity scoring
                    pssm[idx] = -2; // Mismatch penalty
                }
            }
        }
        
        return pssm;
    }
};

// CPU implementation of gapless alignment for comparison
class CPUAlignment {
private:
    static constexpr int ALPHABET_SIZE = 21;
    
public:
    struct Result {
        unsigned int id;
        int score;
        int qEndPos;
        int dbEndPos;
        
        Result(unsigned int id, int score, int qEndPos, int dbEndPos) :
            id(id), score(score), qEndPos(qEndPos), dbEndPos(dbEndPos) {}
    };
    
    static double alignCPU(
        const std::vector<char>& database,
        const std::vector<size_t>& offsets,
        const std::vector<int32_t>& lengths,
        const std::vector<char>& query,
        const std::vector<int8_t>& pssm,
        std::vector<Result>& results,
        int numThreads = -1) {
        
        if (numThreads < 0) {
            numThreads = std::thread::hardware_concurrency();
        }
        
        auto start = std::chrono::high_resolution_clock::now();
        
        size_t numSequences = offsets.size();
        size_t queryLength = query.size();
        
        #pragma omp parallel for num_threads(numThreads)
        for (size_t seqIdx = 0; seqIdx < numSequences; seqIdx++) {
            int maxScore = 0;
            int maxQPos = 0;
            int maxDbPos = 0;
            
            size_t dbOffset = offsets[seqIdx];
            size_t dbLength = lengths[seqIdx];
            
            // Simple gapless alignment
            for (size_t dbPos = 0; dbPos < dbLength; dbPos++) {
                int score = 0;
                size_t maxLen = std::min(queryLength, dbLength - dbPos);
                
                for (size_t i = 0; i < maxLen; i++) {
                    char dbAA = database[dbOffset + dbPos + i];
                    if (dbAA >= ALPHABET_SIZE) dbAA = ALPHABET_SIZE - 1;
                    
                    score += pssm[dbAA * queryLength + i];
                    
                    if (score > maxScore) {
                        maxScore = score;
                        maxQPos = i;
                        maxDbPos = dbPos + i;
                    }
                }
            }
            
            results[seqIdx] = Result(seqIdx, maxScore, maxQPos, maxDbPos);
        }
        
        auto end = std::chrono::high_resolution_clock::now();
        std::chrono::duration<double> diff = end - start;
        return diff.count();
    }
};

class MetalVsCPUBenchmark {
private:
    static constexpr int ALPHABET_SIZE = 21;
    std::vector<FASTAReader::Sequence> antibodySequences;
    AminoAcidConverter converter;
    
public:
    bool loadAntibodySequences(const std::string& filename) {
        antibodySequences = FASTAReader::readFASTA(filename);
        if (antibodySequences.empty()) {
            std::cerr << "Error: No sequences loaded from " << filename << std::endl;
            return false;
        }
        
        std::cout << "Loaded " << antibodySequences.size() << " antibody sequences\n";
        
        // Show statistics
        size_t minLen = 99999, maxLen = 0, totalLen = 0;
        for (const auto& seq : antibodySequences) {
            size_t len = seq.seq.length();
            minLen = std::min(minLen, len);
            maxLen = std::max(maxLen, len);
            totalLen += len;
        }
        
        std::cout << "Sequence length: min=" << minLen << ", max=" << maxLen 
                  << ", avg=" << (totalLen / antibodySequences.size()) << "\n";
        
        return true;
    }
    
    void runBenchmark(bool test25K = false) {
        std::cout << "\n";
        std::cout << "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n";
        std::cout << "          MMseqs2 Metal vs CPU - Real Antibody Sequence Benchmark             \n";
        std::cout << "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n";
        
#ifdef __APPLE__
        // Prepare database from antibody sequences
        std::vector<char> database;
        std::vector<size_t> offsets;
        std::vector<int32_t> lengths;
        std::vector<std::string> names;
        
        // Build database - duplicate sequences if testing 25K
        size_t targetSequences = test25K ? 25000 : antibodySequences.size();
        size_t currentOffset = 0;
        
        for (size_t i = 0; i < targetSequences; i++) {
            size_t seqIdx = i % antibodySequences.size();
            auto converted = converter.convertSequence(antibodySequences[seqIdx].seq);
            
            offsets.push_back(currentOffset);
            lengths.push_back(converted.size());
            names.push_back(antibodySequences[seqIdx].name);
            
            database.insert(database.end(), converted.begin(), converted.end());
            currentOffset += converted.size();
        }
        
        std::cout << "\nDatabase: " << targetSequences << " sequences, "
                  << "Total size: " << (database.size() / 1000000.0) << " MB\n";
        
        // Test configurations using real query sequences
        struct TestConfig {
            size_t queryIdx;
            std::string name;
        };
        
        std::vector<TestConfig> configs = {
            {0, "Query: " + antibodySequences[0].name},
            {10, "Query: " + antibodySequences[10].name},
            {100, "Query: " + antibodySequences[100].name}
        };
        
        for (const auto& config : configs) {
            if (config.queryIdx >= antibodySequences.size()) continue;
            
            std::cout << "\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n";
            std::cout << "📊 " << config.name << "\n";
            std::cout << "   Query length: " << antibodySequences[config.queryIdx].seq.length() << " residues\n";
            std::cout << "   Database: " << targetSequences << " sequences\n";
            
            // Prepare query
            auto querySeq = converter.convertSequence(antibodySequences[config.queryIdx].seq);
            auto pssm = converter.generatePSSM(antibodySequences[config.queryIdx].seq);
            
            // CPU test
            std::vector<CPUAlignment::Result> cpuResults(targetSequences, CPUAlignment::Result(0, 0, 0, 0));
            
            // Warm-up
            CPUAlignment::alignCPU(database, offsets, lengths, querySeq, pssm, cpuResults);
            
            // Timed runs
            const int numRuns = 3;
            double cpuTotalTime = 0;
            for (int i = 0; i < numRuns; i++) {
                double time = CPUAlignment::alignCPU(database, offsets, lengths, querySeq, pssm, cpuResults);
                cpuTotalTime += time;
            }
            double cpuAvgTime = cpuTotalTime / numRuns;
            
            // Calculate GCUPS for CPU
            double totalCells = 0;
            for (size_t i = 0; i < targetSequences; i++) {
                totalCells += lengths[i] * querySeq.size();
            }
            double cpuGCUPS = (totalCells / cpuAvgTime) / 1e9;
            
            std::cout << "\n   🖥️  CPU Performance:\n";
            std::cout << "      • Time: " << std::fixed << std::setprecision(2) 
                     << cpuAvgTime * 1000 << " ms\n";
            std::cout << "      • Speed: " << std::fixed << std::setprecision(2) 
                     << cpuGCUPS << " GCUPS\n";
            
            // Find top CPU hits
            std::vector<CPUAlignment::Result> topCPU = cpuResults;
            std::sort(topCPU.begin(), topCPU.end(), 
                     [](const auto& a, const auto& b) { return a.score > b.score; });
            
            std::cout << "      • Top hits:\n";
            for (int i = 0; i < std::min(3, (int)topCPU.size()); i++) {
                if (topCPU[i].score > 0) {
                    std::cout << "        - " << names[topCPU[i].id] 
                             << " (score: " << topCPU[i].score << ")\n";
                }
            }
            
            // Metal test
            MetalMarv metalMarv(targetSequences, ALPHABET_SIZE, 2048, targetSequences);
            
            void* db = metalMarv.loadDb(database.data(), offsets.data(), lengths.data(), database.size());
            metalMarv.setDb(db);
            
            std::vector<MetalMarv::Result> metalResults(targetSequences, MetalMarv::Result(0, 0, 0, 0));
            
            // Warm-up
            metalMarv.scan(
                reinterpret_cast<const char*>(querySeq.data()),
                querySeq.size(),
                pssm.data(),
                metalResults.data()
            );
            
            // Timed runs
            double metalTotalTime = 0;
            double metalTotalGCUPS = 0;
            size_t metalHits = 0;
            
            for (int i = 0; i < numRuns; i++) {
                auto stats = metalMarv.scan(
                    reinterpret_cast<const char*>(querySeq.data()),
                    querySeq.size(),
                    pssm.data(),
                    metalResults.data()
                );
                metalTotalTime += stats.seconds;
                metalTotalGCUPS += stats.gcups;
                metalHits = stats.results;
            }
            
            double metalAvgTime = metalTotalTime / numRuns;
            double metalAvgGCUPS = metalTotalGCUPS / numRuns;
            
            std::cout << "\n   ⚡ Metal GPU Performance:\n";
            std::cout << "      • Time: " << std::fixed << std::setprecision(2) 
                     << metalAvgTime * 1000 << " ms\n";
            std::cout << "      • Speed: " << std::fixed << std::setprecision(2) 
                     << metalAvgGCUPS << " GCUPS\n";
            std::cout << "      • Hits reported: " << metalHits << "\n";
            
            // Calculate speedup
            double speedup = cpuAvgTime / metalAvgTime;
            
            std::cout << "\n   📈 Performance Comparison:\n";
            std::cout << "      • Time speedup: " << std::fixed << std::setprecision(2) 
                     << speedup << "x faster\n";
            std::cout << "      • Throughput: " << std::fixed << std::setprecision(2) 
                     << (metalAvgGCUPS / cpuGCUPS) << "x higher\n";
            
            // Visual speedup bar
            std::cout << "      • ";
            int barLength = std::min(50, (int)(speedup));
            for (int i = 0; i < barLength; i++) {
                std::cout << "█";
            }
            std::cout << " " << std::fixed << std::setprecision(1) << speedup << "x\n";
        }
        
        std::cout << "\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n";
        std::cout << "🏆 SUMMARY\n";
        std::cout << "• Database: " << (test25K ? "25,000" : "1,304") << " real antibody heavy chain sequences\n";
        std::cout << "• CPU uses all available cores with multithreading\n";
        std::cout << "• Metal GPU uses Apple Silicon unified memory\n";
        std::cout << "• Both perform gapless alignment with BLOSUM62-like scoring\n";
        std::cout << "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n";
        
#else
        std::cout << "Metal tests only available on macOS\n";
#endif
    }
};

int main(int argc, char* argv[]) {
    try {
        MetalVsCPUBenchmark benchmark;
        
        // Path to antibody sequences
        std::string fastaFile = "antibody_heavy_sequences.fasta";
        if (argc > 1) {
            fastaFile = argv[1];
        }
        
        // Check for 25K test flag
        bool test25K = false;
        for (int i = 1; i < argc; i++) {
            if (std::string(argv[i]) == "--25k") {
                test25K = true;
                std::cout << "Testing with 25,000 sequences (duplicated from original set)\n";
            }
        }
        
        if (!benchmark.loadAntibodySequences(fastaFile)) {
            std::cerr << "Failed to load sequences. Usage: " << argv[0] 
                     << " [fasta_file] [--25k]\n";
            return 1;
        }
        
        benchmark.runBenchmark(test25K);
        
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Test failed with exception: " << e.what() << std::endl;
        return 1;
    }
}