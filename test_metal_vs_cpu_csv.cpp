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
        const char* aa_order = "ARNDCQEGHILKMFPSTWYV";
        for (int i = 0; i < 20; i++) {
            aa_to_int[aa_order[i]] = i;
        }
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
                result.push_back(20);
            }
        }
        
        return result;
    }
    
    std::vector<int8_t> generatePSSM(const std::string& seq) {
        std::vector<int8_t> pssm(ALPHABET_SIZE * seq.length());
        
        for (size_t pos = 0; pos < seq.length(); pos++) {
            char aa = std::toupper(seq[pos]);
            int aa_idx = aa_to_int.count(aa) ? aa_to_int[aa] : 20;
            
            for (int target = 0; target < ALPHABET_SIZE; target++) {
                int idx = target * seq.length() + pos;
                
                if (target == aa_idx) {
                    pssm[idx] = 4;
                } else if (target == 20 || aa_idx == 20) {
                    pssm[idx] = -1;
                } else {
                    pssm[idx] = -2;
                }
            }
        }
        
        return pssm;
    }
};

// CPU implementation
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

// CSV output writer
class CSVWriter {
private:
    std::ofstream file;
    bool firstRow = true;
    
public:
    CSVWriter(const std::string& filename) {
        file.open(filename);
        // Write header
        file << "test_name,db_size,query_name,query_length,cpu_time_ms,cpu_gcups,metal_time_ms,metal_gcups,speedup,top_hit_cpu,top_score_cpu,top_hit_metal,top_score_metal\n";
    }
    
    ~CSVWriter() {
        if (file.is_open()) {
            file.close();
        }
    }
    
    void writeRow(const std::string& testName,
                  size_t dbSize,
                  const std::string& queryName,
                  size_t queryLength,
                  double cpuTimeMs,
                  double cpuGCUPS,
                  double metalTimeMs,
                  double metalGCUPS,
                  double speedup,
                  const std::string& topHitCPU,
                  int topScoreCPU,
                  const std::string& topHitMetal,
                  int topScoreMetal) {
        
        file << testName << ","
             << dbSize << ","
             << queryName << ","
             << queryLength << ","
             << std::fixed << std::setprecision(3) << cpuTimeMs << ","
             << std::fixed << std::setprecision(2) << cpuGCUPS << ","
             << std::fixed << std::setprecision(3) << metalTimeMs << ","
             << std::fixed << std::setprecision(2) << metalGCUPS << ","
             << std::fixed << std::setprecision(2) << speedup << ","
             << topHitCPU << ","
             << topScoreCPU << ","
             << topHitMetal << ","
             << topScoreMetal << "\n";
        
        file.flush();
    }
};

class MetalVsCPUBenchmark {
private:
    static constexpr int ALPHABET_SIZE = 21;
    std::vector<FASTAReader::Sequence> antibodySequences;
    AminoAcidConverter converter;
    CSVWriter* csvWriter;
    
public:
    MetalVsCPUBenchmark() : csvWriter(nullptr) {}
    
    ~MetalVsCPUBenchmark() {
        if (csvWriter) delete csvWriter;
    }
    
    bool loadAntibodySequences(const std::string& filename) {
        antibodySequences = FASTAReader::readFASTA(filename);
        if (antibodySequences.empty()) {
            std::cerr << "Error: No sequences loaded from " << filename << std::endl;
            return false;
        }
        
        std::cout << "Loaded " << antibodySequences.size() << " antibody sequences\n";
        
        size_t minLen = 99999, maxLen = 0, totalLen = 0;
        for (const auto& seq : antibodySequences) {
            size_t len = seq.seq.length();
            minLen = std::min(minLen, len);
            maxLen = std::max(maxLen, len);
            totalLen += len;
        }
        
        std::cout << "Sequence length: min=" << minLen << ", max=" << maxLen 
                  << ", avg=" << (totalLen / antibodySequences.size()) << "\n\n";
        
        return true;
    }
    
    void runBenchmark(const std::string& outputFile, bool test25K = false) {
        csvWriter = new CSVWriter(outputFile);
        
        std::cout << "Writing results to: " << outputFile << "\n";
        std::cout << "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n";
        
#ifdef __APPLE__
        // Test different database sizes
        std::vector<size_t> dbSizes = {100, 500, 1000, antibodySequences.size()};
        if (test25K) {
            dbSizes.push_back(25000);
        }
        
        // Test with multiple query sequences
        std::vector<size_t> queryIndices = {0, 10, 50, 100, 200};
        
        for (size_t dbSize : dbSizes) {
            std::cout << "\nTesting database size: " << dbSize << " sequences\n";
            
            // Prepare database
            std::vector<char> database;
            std::vector<size_t> offsets;
            std::vector<int32_t> lengths;
            std::vector<std::string> names;
            
            size_t currentOffset = 0;
            for (size_t i = 0; i < dbSize; i++) {
                size_t seqIdx = i % antibodySequences.size();
                auto converted = converter.convertSequence(antibodySequences[seqIdx].seq);
                
                offsets.push_back(currentOffset);
                lengths.push_back(converted.size());
                names.push_back(antibodySequences[seqIdx].name);
                
                database.insert(database.end(), converted.begin(), converted.end());
                currentOffset += converted.size();
            }
            
            for (size_t queryIdx : queryIndices) {
                if (queryIdx >= antibodySequences.size()) continue;
                
                std::string queryName = antibodySequences[queryIdx].name;
                // Clean query name for CSV
                std::replace(queryName.begin(), queryName.end(), ',', '_');
                
                auto querySeq = converter.convertSequence(antibodySequences[queryIdx].seq);
                auto pssm = converter.generatePSSM(antibodySequences[queryIdx].seq);
                
                std::cout << "  Query: " << queryName.substr(0, 30) << "... ";
                
                // CPU test
                std::vector<CPUAlignment::Result> cpuResults(dbSize, CPUAlignment::Result(0, 0, 0, 0));
                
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
                
                // Calculate GCUPS
                double totalCells = 0;
                for (size_t i = 0; i < dbSize; i++) {
                    totalCells += lengths[i] * querySeq.size();
                }
                double cpuGCUPS = (totalCells / cpuAvgTime) / 1e9;
                
                // Find top CPU hit
                auto topCPU = *std::max_element(cpuResults.begin(), cpuResults.end(),
                    [](const auto& a, const auto& b) { return a.score < b.score; });
                std::string topCPUName = names[topCPU.id];
                std::replace(topCPUName.begin(), topCPUName.end(), ',', '_');
                
                // Metal test
                MetalMarv metalMarv(dbSize, ALPHABET_SIZE, 2048, dbSize);
                
                void* db = metalMarv.loadDb(database.data(), offsets.data(), lengths.data(), database.size());
                metalMarv.setDb(db);
                
                std::vector<MetalMarv::Result> metalResults(dbSize, MetalMarv::Result(0, 0, 0, 0));
                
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
                
                for (int i = 0; i < numRuns; i++) {
                    auto stats = metalMarv.scan(
                        reinterpret_cast<const char*>(querySeq.data()),
                        querySeq.size(),
                        pssm.data(),
                        metalResults.data()
                    );
                    metalTotalTime += stats.seconds;
                    metalTotalGCUPS += stats.gcups;
                }
                
                double metalAvgTime = metalTotalTime / numRuns;
                double metalAvgGCUPS = metalTotalGCUPS / numRuns;
                
                // Find top Metal hit (if any)
                std::string topMetalName = "none";
                int topMetalScore = 0;
                for (const auto& result : metalResults) {
                    if (result.score > topMetalScore) {
                        topMetalScore = result.score;
                        topMetalName = names[result.id];
                        std::replace(topMetalName.begin(), topMetalName.end(), ',', '_');
                    }
                }
                
                // Calculate speedup
                double speedup = cpuAvgTime / metalAvgTime;
                
                // Write to CSV
                csvWriter->writeRow(
                    "antibody_alignment",
                    dbSize,
                    queryName,
                    querySeq.size(),
                    cpuAvgTime * 1000,
                    cpuGCUPS,
                    metalAvgTime * 1000,
                    metalAvgGCUPS,
                    speedup,
                    topCPUName,
                    topCPU.score,
                    topMetalName,
                    topMetalScore
                );
                
                std::cout << "CPU: " << std::fixed << std::setprecision(2) << cpuAvgTime * 1000 
                         << "ms, Metal: " << metalAvgTime * 1000 
                         << "ms, Speedup: " << speedup << "x\n";
            }
        }
        
        std::cout << "\n━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n";
        std::cout << "✅ Results saved to: " << outputFile << "\n";
        std::cout << "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n";
        
#else
        std::cout << "Metal tests only available on macOS\n";
#endif
    }
};

int main(int argc, char* argv[]) {
    try {
        MetalVsCPUBenchmark benchmark;
        
        // Default paths
        std::string fastaFile = "antibody_heavy_sequences.fasta";
        std::string outputFile = "metal_vs_cpu_results.csv";
        bool test25K = false;
        
        // Parse arguments
        for (int i = 1; i < argc; i++) {
            if (std::string(argv[i]) == "--25k") {
                test25K = true;
            } else if (std::string(argv[i]) == "--output" && i + 1 < argc) {
                outputFile = argv[++i];
            } else if (std::string(argv[i]) == "--help") {
                std::cout << "Usage: " << argv[0] << " [fasta_file] [--25k] [--output output.csv]\n";
                return 0;
            } else if (!std::ifstream(argv[i]).good()) {
                std::cerr << "File not found: " << argv[i] << "\n";
                return 1;
            } else {
                fastaFile = argv[i];
            }
        }
        
        if (!benchmark.loadAntibodySequences(fastaFile)) {
            std::cerr << "Failed to load sequences from: " << fastaFile << "\n";
            return 1;
        }
        
        benchmark.runBenchmark(outputFile, test25K);
        
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Test failed with exception: " << e.what() << std::endl;
        return 1;
    }
}