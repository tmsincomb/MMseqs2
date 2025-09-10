// Comprehensive CPU vs Metal GPU Performance Comparison Test
#include <iostream>
#include <vector>
#include <cstring>
#include <random>
#include <chrono>
#include <thread>
#include <iomanip>
#include <algorithm>
#include <numeric>

#ifdef __APPLE__
#include "lib/libmetal/include/MetalMarv.h"
#include <mach/mach.h>
#include <mach/mach_time.h>
#include <sys/sysctl.h>
#endif

// Simple CPU implementation for comparison
class CPUAlignment {
private:
    static constexpr int ALPHABET_SIZE = 21;
    
    // Simplified BLOSUM62 scoring matrix
    static constexpr int BLOSUM62[21][21] = {
        { 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0,-2},
        {-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3,-1},
        {-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3, 3},
        {-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3, 4},
        { 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1,-3},
        {-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2, 0},
        {-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2, 1},
        { 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3,-1},
        {-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3, 0},
        {-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3,-3},
        {-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1,-4},
        {-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2, 0},
        {-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1,-3},
        {-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1,-3},
        {-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2,-2},
        { 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2, 0},
        { 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0,-1},
        {-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3,-4},
        {-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1,-3},
        { 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4,-3},
        {-2,-1, 3, 4,-3, 0, 1,-1, 0,-3,-4, 0,-3,-3,-2, 0,-1,-4,-3,-3, 4}
    };
    
public:
    struct Result {
        unsigned int id;
        int score;
        int qEndPos;
        int dbEndPos;
        
        Result(unsigned int id = 0, int score = 0, int qEndPos = 0, int dbEndPos = 0) :
            id(id), score(score), qEndPos(qEndPos), dbEndPos(dbEndPos) {}
    };
    
    struct Stats {
        size_t results;
        double seconds;
        double gcups;
    };
    
    // Gapless alignment using CPU
    static Stats alignGaplessCPU(
        const std::vector<char>& database,
        const std::vector<size_t>& offsets,
        const std::vector<int32_t>& lengths,
        const std::vector<char>& query,
        const std::vector<int8_t>& pssm,
        std::vector<Result>& results,
        int numThreads = 0
    ) {
        auto start = std::chrono::high_resolution_clock::now();
        Stats stats = {0, 0.0, 0.0};
        
        if (numThreads == 0) {
            numThreads = std::thread::hardware_concurrency();
        }
        
        size_t numSequences = offsets.size();
        std::vector<std::vector<Result>> threadResults(numThreads);
        
        // Parallel processing using threads
        std::vector<std::thread> threads;
        for (int t = 0; t < numThreads; t++) {
            threads.emplace_back([&, t]() {
                size_t start_idx = (numSequences * t) / numThreads;
                size_t end_idx = (numSequences * (t + 1)) / numThreads;
                
                for (size_t seqIdx = start_idx; seqIdx < end_idx; seqIdx++) {
                    size_t dbOffset = offsets[seqIdx];
                    size_t dbLength = lengths[seqIdx];
                    
                    int maxScore = 0;
                    int maxQPos = 0;
                    int maxDbPos = 0;
                    
                    // Gapless alignment - scan all diagonal positions
                    for (size_t diagStart = 0; diagStart < dbLength; diagStart++) {
                        int score = 0;
                        size_t qPos = 0;
                        size_t dbPos = diagStart;
                        
                        while (qPos < query.size() && dbPos < dbLength) {
                            char dbChar = database[dbOffset + dbPos];
                            char qChar = query[qPos];
                            
                            // Use PSSM if provided, otherwise use BLOSUM62
                            int matchScore;
                            if (!pssm.empty()) {
                                matchScore = pssm[dbChar * query.size() + qPos];
                            } else {
                                if (dbChar < 21 && qChar < 21) {
                                    matchScore = BLOSUM62[qChar][dbChar];
                                } else {
                                    matchScore = -2; // Penalty for unknown
                                }
                            }
                            
                            score += matchScore;
                            if (score < 0) score = 0; // Reset negative scores
                            
                            if (score > maxScore) {
                                maxScore = score;
                                maxQPos = qPos;
                                maxDbPos = dbPos;
                            }
                            
                            qPos++;
                            dbPos++;
                        }
                    }
                    
                    // Also scan starting from query positions
                    for (size_t diagStart = 1; diagStart < query.size(); diagStart++) {
                        int score = 0;
                        size_t qPos = diagStart;
                        size_t dbPos = 0;
                        
                        while (qPos < query.size() && dbPos < dbLength) {
                            char dbChar = database[dbOffset + dbPos];
                            char qChar = query[qPos];
                            
                            int matchScore;
                            if (!pssm.empty()) {
                                matchScore = pssm[dbChar * query.size() + qPos];
                            } else {
                                if (dbChar < 21 && qChar < 21) {
                                    matchScore = BLOSUM62[qChar][dbChar];
                                } else {
                                    matchScore = -2;
                                }
                            }
                            
                            score += matchScore;
                            if (score < 0) score = 0;
                            
                            if (score > maxScore) {
                                maxScore = score;
                                maxQPos = qPos;
                                maxDbPos = dbPos;
                            }
                            
                            qPos++;
                            dbPos++;
                        }
                    }
                    
                    if (maxScore > 20) { // Threshold
                        threadResults[t].emplace_back(seqIdx, maxScore, maxQPos, maxDbPos);
                    }
                }
            });
        }
        
        // Wait for all threads
        for (auto& t : threads) {
            t.join();
        }
        
        // Merge results
        size_t totalResults = 0;
        for (const auto& tr : threadResults) {
            totalResults += tr.size();
        }
        
        results.clear();
        results.reserve(totalResults);
        for (const auto& tr : threadResults) {
            results.insert(results.end(), tr.begin(), tr.end());
        }
        
        // Sort by score
        std::sort(results.begin(), results.end(), 
                  [](const Result& a, const Result& b) { return a.score > b.score; });
        
        auto end = std::chrono::high_resolution_clock::now();
        std::chrono::duration<double> diff = end - start;
        stats.seconds = diff.count();
        stats.results = results.size();
        
        // Calculate GCUPS
        double totalCells = double(query.size()) * double(database.size());
        stats.gcups = (totalCells / 1e9) / stats.seconds;
        
        return stats;
    }
};

// Test class for comparing CPU vs Metal
class BenchmarkCPUvsMetal {
private:
    static constexpr int ALPHABET_SIZE = 21;
    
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
    
    static void printSeparator() {
        std::cout << "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━" << std::endl;
    }
    
public:
    static void runComparison() {
        std::cout << "\n";
        printSeparator();
        std::cout << "                    🏁 CPU vs Metal GPU Performance Comparison 🏁" << std::endl;
        printSeparator();
        std::cout << "Hardware: " << std::flush;
        
#ifdef __APPLE__
        // Get CPU info
        size_t size = 0;
        sysctlbyname("machdep.cpu.brand_string", nullptr, &size, nullptr, 0);
        std::vector<char> cpu_brand(size);
        sysctlbyname("machdep.cpu.brand_string", cpu_brand.data(), &size, nullptr, 0);
        std::cout << cpu_brand.data() << std::endl;
        
        int cpu_cores = std::thread::hardware_concurrency();
        std::cout << "CPU Cores: " << cpu_cores << " (Performance + Efficiency cores)" << std::endl;
#endif
        
        // Test configurations
        struct TestConfig {
            size_t numSequences;
            size_t avgSeqLength;
            size_t queryLength;
            const char* description;
        };
        
        std::vector<TestConfig> configs = {
            {100, 300, 128, "Small dataset"},
            {500, 300, 256, "Medium dataset"},
            {1000, 300, 256, "Large dataset"},
            {2000, 300, 512, "Extra large dataset"},
            {5000, 300, 512, "Huge dataset"}
        };
        
        std::cout << "\n";
        printSeparator();
        
        for (const auto& config : configs) {
            std::cout << "\n📊 Test: " << config.description << std::endl;
            std::cout << "   Database: " << config.numSequences << " sequences × " 
                     << config.avgSeqLength << " residues" << std::endl;
            std::cout << "   Query: " << config.queryLength << " residues" << std::endl;
            std::cout << "   Total cells: " << std::fixed << std::setprecision(2) 
                     << (config.numSequences * config.avgSeqLength * config.queryLength) / 1e9 
                     << " billion" << std::endl;
            
            // Generate test data
            std::vector<char> database;
            std::vector<size_t> offsets;
            std::vector<int32_t> lengths;
            
            size_t currentOffset = 0;
            for (size_t i = 0; i < config.numSequences; i++) {
                size_t seqLength = config.avgSeqLength + (rand() % 100 - 50); // Some variation
                auto sequence = generateRandomSequence(seqLength);
                
                offsets.push_back(currentOffset);
                lengths.push_back(seqLength);
                
                database.insert(database.end(), sequence.begin(), sequence.end());
                currentOffset += seqLength;
            }
            
            auto query = generateRandomSequence(config.queryLength);
            auto pssm = generateRandomPSSM(config.queryLength);
            
            std::cout << "\n";
            
            // ===== CPU Test =====
            std::cout << "   🖥️  CPU Performance:" << std::endl;
            std::vector<CPUAlignment::Result> cpuResults;
            
            // Warm-up
            CPUAlignment::alignGaplessCPU(database, offsets, lengths, query, pssm, cpuResults);
            
            // Timed runs
            const int numRuns = 3;
            double cpuTotalTime = 0;
            double cpuTotalGCUPS = 0;
            
            for (int run = 0; run < numRuns; run++) {
                auto stats = CPUAlignment::alignGaplessCPU(
                    database, offsets, lengths, query, pssm, cpuResults
                );
                cpuTotalTime += stats.seconds;
                cpuTotalGCUPS += stats.gcups;
            }
            
            double cpuAvgTime = cpuTotalTime / numRuns;
            double cpuAvgGCUPS = cpuTotalGCUPS / numRuns;
            
            std::cout << "      • Time: " << std::fixed << std::setprecision(2) 
                     << cpuAvgTime * 1000 << " ms" << std::endl;
            std::cout << "      • Speed: " << std::fixed << std::setprecision(2) 
                     << cpuAvgGCUPS << " GCUPS" << std::endl;
            std::cout << "      • Hits: " << cpuResults.size() << std::endl;
            
#ifdef __APPLE__
            // ===== Metal GPU Test =====
            std::cout << "\n   ⚡ Metal GPU Performance:" << std::endl;
            
            try {
                MetalMarv metalMarv(config.numSequences, ALPHABET_SIZE, 2048, config.numSequences);
                
                void* db = metalMarv.loadDb(database.data(), offsets.data(), lengths.data(), database.size());
                metalMarv.setDb(db);
                
                std::vector<MetalMarv::Result> metalResults(config.numSequences, MetalMarv::Result(0, 0, 0, 0));
                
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
                
                for (int run = 0; run < numRuns; run++) {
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
                
                std::cout << "      • Time: " << std::fixed << std::setprecision(2) 
                         << metalAvgTime * 1000 << " ms" << std::endl;
                std::cout << "      • Speed: " << std::fixed << std::setprecision(2) 
                         << metalAvgGCUPS << " GCUPS" << std::endl;
                std::cout << "      • Hits: " << metalHits << std::endl;
                
                // ===== Speedup Calculation =====
                double speedup = cpuAvgTime / metalAvgTime;
                double throughputRatio = metalAvgGCUPS / cpuAvgGCUPS;
                
                std::cout << "\n   📈 Speedup Analysis:" << std::endl;
                std::cout << "      • Time speedup: " << std::fixed << std::setprecision(2) 
                         << speedup << "x faster" << std::endl;
                std::cout << "      • Throughput ratio: " << std::fixed << std::setprecision(2) 
                         << throughputRatio << "x higher" << std::endl;
                
                // Visual speedup bar
                std::cout << "      • ";
                int barLength = std::min(50, int(speedup * 5));
                for (int i = 0; i < barLength; i++) {
                    std::cout << "█";
                }
                std::cout << " " << speedup << "x" << std::endl;
                
            } catch (const std::exception& e) {
                std::cout << "      Metal GPU not available: " << e.what() << std::endl;
            }
#else
            std::cout << "\n   ⚠️  Metal GPU not available on this platform" << std::endl;
#endif
            
            printSeparator();
        }
        
        // Summary
        std::cout << "\n🏆 SUMMARY" << std::endl;
        std::cout << "• CPU implementation uses all available cores with multithreading" << std::endl;
        std::cout << "• Metal GPU uses Apple Silicon's unified memory architecture" << std::endl;
        std::cout << "• Speedup increases with larger datasets due to GPU parallelization" << std::endl;
        std::cout << "• Results may vary based on system load and thermal throttling" << std::endl;
        printSeparator();
    }
};

int main(int argc, char* argv[]) {
    std::cout << std::fixed << std::setprecision(2);
    
    try {
        BenchmarkCPUvsMetal::runComparison();
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }
}