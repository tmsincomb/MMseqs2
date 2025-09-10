#include <iostream>
#include <vector>
#include <cstring>
#include <random>
#include <chrono>
#include <iomanip>
#include <thread>

#ifdef __APPLE__
#include "MetalMarv.h"
#endif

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
    
    // Generate random sequence
    static std::vector<char> generateRandomSequence(size_t length) {
        std::vector<char> sequence(length);
        std::random_device rd;
        std::mt19937 gen(rd());
        std::uniform_int_distribution<> dis(0, ALPHABET_SIZE - 1);
        
        for (size_t i = 0; i < length; i++) {
            sequence[i] = dis(gen);
        }
        
        return sequence;
    }
    
    // Generate random PSSM
    static std::vector<int8_t> generateRandomPSSM(size_t queryLength) {
        std::vector<int8_t> pssm(ALPHABET_SIZE * queryLength);
        std::random_device rd;
        std::mt19937 gen(rd());
        std::uniform_int_distribution<> dis(-10, 10);
        
        for (size_t i = 0; i < pssm.size(); i++) {
            pssm[i] = dis(gen);
        }
        
        return pssm;
    }
    
public:
    static void runBenchmark() {
        std::cout << "\n";
        std::cout << "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n";
        std::cout << "                  MMseqs2 Metal vs CPU Performance Benchmark                   \n";
        std::cout << "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n";
        
#ifdef __APPLE__
        // Test configurations
        struct TestConfig {
            size_t dbSize;
            size_t seqLength;
            size_t queryLength;
            const char* name;
        };
        
        std::vector<TestConfig> configs = {
            {100, 300, 128, "Small dataset"},
            {500, 300, 256, "Medium dataset"},
            {1000, 300, 256, "Large dataset"},
            {5000, 300, 512, "Extra large dataset"},
            {10000, 300, 512, "Huge dataset"}
        };
        
        for (const auto& config : configs) {
            std::cout << "\n📊 Test: " << config.name << "\n";
            std::cout << "   Database: " << config.dbSize << " sequences × " 
                     << config.seqLength << " residues\n";
            std::cout << "   Query: " << config.queryLength << " residues\n";
            
            // Create database
            std::vector<char> database;
            std::vector<size_t> offsets;
            std::vector<int32_t> lengths;
            
            size_t currentOffset = 0;
            for (size_t i = 0; i < config.dbSize; i++) {
                auto sequence = generateRandomSequence(config.seqLength);
                
                offsets.push_back(currentOffset);
                lengths.push_back(config.seqLength);
                
                database.insert(database.end(), sequence.begin(), sequence.end());
                currentOffset += config.seqLength;
            }
            
            // Create query
            auto query = generateRandomSequence(config.queryLength);
            auto pssm = generateRandomPSSM(config.queryLength);
            
            // CPU test
            std::vector<CPUAlignment::Result> cpuResults(config.dbSize, CPUAlignment::Result(0, 0, 0, 0));
            
            // Warm-up
            CPUAlignment::alignCPU(database, offsets, lengths, query, pssm, cpuResults);
            
            // Timed runs
            const int numRuns = 5;
            double cpuTotalTime = 0;
            for (int i = 0; i < numRuns; i++) {
                double time = CPUAlignment::alignCPU(database, offsets, lengths, query, pssm, cpuResults);
                cpuTotalTime += time;
            }
            double cpuAvgTime = cpuTotalTime / numRuns;
            
            // Calculate GCUPS for CPU
            double totalCells = (double)config.dbSize * config.seqLength * config.queryLength;
            double cpuGCUPS = (totalCells / cpuAvgTime) / 1e9;
            
            std::cout << "\n   🖥️  CPU Performance:\n";
            std::cout << "      • Time: " << std::fixed << std::setprecision(2) 
                     << cpuAvgTime * 1000 << " ms\n";
            std::cout << "      • Speed: " << std::fixed << std::setprecision(2) 
                     << cpuGCUPS << " GCUPS\n";
            
            // Count hits
            int cpuHits = 0;
            for (const auto& result : cpuResults) {
                if (result.score > 0) cpuHits++;
            }
            std::cout << "      • Hits: " << cpuHits << "\n";
            
            // Metal test
            MetalMarv metalMarv(config.dbSize, ALPHABET_SIZE, 2048, config.dbSize);
            
            void* db = metalMarv.loadDb(database.data(), offsets.data(), lengths.data(), database.size());
            metalMarv.setDb(db);
            
            std::vector<MetalMarv::Result> metalResults(config.dbSize, MetalMarv::Result(0, 0, 0, 0));
            
            // Warm-up
            metalMarv.scan(
                reinterpret_cast<const char*>(query.data()),
                config.queryLength,
                pssm.data(),
                metalResults.data()
            );
            
            // Timed runs
            double metalTotalTime = 0;
            double metalTotalGCUPS = 0;
            size_t metalHits = 0;
            
            for (int i = 0; i < numRuns; i++) {
                auto stats = metalMarv.scan(
                    reinterpret_cast<const char*>(query.data()),
                    config.queryLength,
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
            std::cout << "      • Hits: " << metalHits << "\n";
            
            // Calculate speedup
            double speedup = cpuAvgTime / metalAvgTime;
            
            std::cout << "\n   📈 Speedup Analysis:\n";
            std::cout << "      • Time speedup: " << std::fixed << std::setprecision(2) 
                     << speedup << "x faster\n";
            std::cout << "      • Throughput ratio: " << std::fixed << std::setprecision(2) 
                     << (metalAvgGCUPS / cpuGCUPS) << "x higher\n";
            
            // Visual speedup bar
            std::cout << "      • ";
            int barLength = std::min(50, (int)(speedup * 2));
            for (int i = 0; i < barLength; i++) {
                std::cout << "█";
            }
            std::cout << " " << std::fixed << std::setprecision(2) << speedup << "x\n";
            
            std::cout << "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n";
        }
        
        std::cout << "\n🏆 SUMMARY\n";
        std::cout << "• CPU implementation uses all available cores with OpenMP\n";
        std::cout << "• Metal GPU uses Apple Silicon's unified memory architecture\n";
        std::cout << "• Both implementations perform gapless alignment\n";
        std::cout << "• Speedup increases with larger datasets due to GPU parallelization\n";
        std::cout << "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n";
        
#else
        std::cout << "Metal tests only available on macOS\n";
#endif
    }
};

int main(int argc, char* argv[]) {
    try {
        MetalVsCPUBenchmark::runBenchmark();
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Test failed with exception: " << e.what() << std::endl;
        return 1;
    }
}