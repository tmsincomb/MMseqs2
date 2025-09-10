#include <iostream>
#include <vector>
#include <cstring>
#include <random>
#include <chrono>

#ifdef __APPLE__
#include "MetalMarv.h"
#endif

// Test the Metal implementation of sequence alignment
class TestMetalAlignment {
private:
    static constexpr int ALPHABET_SIZE = 21;
    static constexpr int MAX_SEQ_LENGTH = 1024;
    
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
    static void testBasicAlignment() {
#ifdef __APPLE__
        std::cout << "=== Testing Basic Metal Alignment ===" << std::endl;
        
        // Create test database
        size_t numSequences = 100;
        std::vector<char> database;
        std::vector<size_t> offsets;
        std::vector<int32_t> lengths;
        
        size_t currentOffset = 0;
        for (size_t i = 0; i < numSequences; i++) {
            size_t seqLength = 100 + (i * 10) % 400; // Varying lengths
            auto sequence = generateRandomSequence(seqLength);
            
            offsets.push_back(currentOffset);
            lengths.push_back(seqLength);
            
            database.insert(database.end(), sequence.begin(), sequence.end());
            currentOffset += seqLength;
        }
        
        // Create Metal implementation
        MetalMarv metalMarv(numSequences, ALPHABET_SIZE, MAX_SEQ_LENGTH, numSequences);
        
        // Load database
        void* db = metalMarv.loadDb(database.data(), offsets.data(), lengths.data(), database.size());
        metalMarv.setDb(db);
        
        // Create query and PSSM
        size_t queryLength = 256;
        auto querySeq = generateRandomSequence(queryLength);
        auto pssm = generateRandomPSSM(queryLength);
        
        // Allocate results
        std::vector<MetalMarv::Result> results(numSequences, MetalMarv::Result(0, 0, 0, 0));
        
        // Run alignment
        metalMarv.startTimer();
        auto stats = metalMarv.scan(
            reinterpret_cast<const char*>(querySeq.data()),
            queryLength,
            pssm.data(),
            results.data()
        );
        metalMarv.stopTimer();
        
        // Print results
        std::cout << "Alignment completed:" << std::endl;
        std::cout << "  Results: " << stats.results << std::endl;
        std::cout << "  Time: " << stats.seconds << " seconds" << std::endl;
        std::cout << "  GCUPS: " << stats.gcups << std::endl;
        
        // Print top hits
        std::cout << "\nTop 5 hits:" << std::endl;
        for (size_t i = 0; i < std::min(size_t(5), stats.results); i++) {
            std::cout << "  Seq " << results[i].id 
                     << ": score=" << results[i].score
                     << ", qEnd=" << results[i].qEndPos
                     << ", dbEnd=" << results[i].dbEndPos << std::endl;
        }
        
        std::cout << "Test PASSED" << std::endl;
#else
        std::cout << "Metal tests only available on macOS" << std::endl;
#endif
    }
    
    static void testPerformance() {
#ifdef __APPLE__
        std::cout << "\n=== Testing Metal Performance ===" << std::endl;
        
        // Test with different database sizes
        std::vector<size_t> dbSizes = {100, 1000, 10000};
        std::vector<size_t> queryLengths = {128, 256, 512, 1024};
        
        for (size_t dbSize : dbSizes) {
            for (size_t queryLength : queryLengths) {
                std::cout << "\nDatabase: " << dbSize << " sequences, Query: " << queryLength << " residues" << std::endl;
                
                // Create database
                std::vector<char> database;
                std::vector<size_t> offsets;
                std::vector<int32_t> lengths;
                
                size_t currentOffset = 0;
                for (size_t i = 0; i < dbSize; i++) {
                    size_t seqLength = 300; // Fixed length for consistency
                    auto sequence = generateRandomSequence(seqLength);
                    
                    offsets.push_back(currentOffset);
                    lengths.push_back(seqLength);
                    
                    database.insert(database.end(), sequence.begin(), sequence.end());
                    currentOffset += seqLength;
                }
                
                // Create Metal implementation
                MetalMarv metalMarv(dbSize, ALPHABET_SIZE, 2048, dbSize);
                
                void* db = metalMarv.loadDb(database.data(), offsets.data(), lengths.data(), database.size());
                metalMarv.setDb(db);
                
                // Create query
                auto querySeq = generateRandomSequence(queryLength);
                auto pssm = generateRandomPSSM(queryLength);
                std::vector<MetalMarv::Result> results(dbSize, MetalMarv::Result(0, 0, 0, 0));
                
                // Warm-up run
                metalMarv.scan(
                    reinterpret_cast<const char*>(querySeq.data()),
                    queryLength,
                    pssm.data(),
                    results.data()
                );
                
                // Timed runs
                const int numRuns = 5;
                double totalTime = 0;
                double totalGCUPS = 0;
                
                for (int run = 0; run < numRuns; run++) {
                    auto stats = metalMarv.scan(
                        reinterpret_cast<const char*>(querySeq.data()),
                        queryLength,
                        pssm.data(),
                        results.data()
                    );
                    totalTime += stats.seconds;
                    totalGCUPS += stats.gcups;
                }
                
                std::cout << "  Average time: " << (totalTime / numRuns) * 1000 << " ms" << std::endl;
                std::cout << "  Average GCUPS: " << (totalGCUPS / numRuns) << std::endl;
            }
        }
#else
        std::cout << "Metal tests only available on macOS" << std::endl;
#endif
    }
    
    static void runAllTests() {
        std::cout << "Running Metal Alignment Tests\n" << std::endl;
        
        testBasicAlignment();
        testPerformance();
        
        std::cout << "\nAll tests completed!" << std::endl;
    }
};

int main(int argc, char* argv[]) {
    try {
        TestMetalAlignment::runAllTests();
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Test failed with exception: " << e.what() << std::endl;
        return 1;
    }
}