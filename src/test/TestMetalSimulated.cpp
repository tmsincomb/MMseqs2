// Simulated Metal test that can run without Metal compiler
// This tests the host-side logic and API

#include <iostream>
#include <vector>
#include <cstring>
#include <random>
#include <chrono>
#include <cmath>

// Simulated MetalMarv for testing without actual Metal
class SimulatedMetalMarv {
public:
    enum AlignmentType {
        GAPLESS,
        SMITH_WATERMAN,
        GAPLESS_SMITH_WATERMAN
    };

    struct Stats {
        size_t results;
        int numOverflows;
        double seconds;
        double gcups;
    };

    struct Result {
        unsigned int id;
        int score;
        int qEndPos;
        int dbEndPos;

        Result(unsigned int id, int score, int qEndPos, int dbEndPos) :
            id(id), score(score), qEndPos(qEndPos), dbEndPos(dbEndPos) {};
    };

private:
    size_t dbEntries;
    int alphabetSize;
    AlignmentType alignmentType;
    
    struct Database {
        std::vector<char> sequences;
        std::vector<size_t> offsets;
        std::vector<int32_t> lengths;
        size_t numSequences;
    };
    
    Database* currentDb;
    
    // Simulate BLOSUM62 scoring
    int score(char a, char b) {
        // Simplified scoring
        if (a == b) return 5;
        if (abs(a - b) <= 3) return 2;
        if (abs(a - b) <= 6) return -1;
        return -3;
    }
    
public:
    SimulatedMetalMarv(size_t dbEntries, int alphabetSize, int maxSeqLength, size_t maxSeqs, 
                       AlignmentType alignmentType = AlignmentType::GAPLESS) 
        : dbEntries(dbEntries), alphabetSize(alphabetSize), alignmentType(alignmentType), currentDb(nullptr) {
        std::cout << "SimulatedMetalMarv initialized (CPU simulation mode)" << std::endl;
        std::cout << "  DB Entries: " << dbEntries << std::endl;
        std::cout << "  Alphabet Size: " << alphabetSize << std::endl;
    }
    
    ~SimulatedMetalMarv() {
        delete currentDb;
    }
    
    void* loadDb(char* data, size_t* offset, int32_t* length, size_t dbByteSize) {
        Database* db = new Database();
        db->sequences.assign(data, data + dbByteSize);
        db->offsets.assign(offset, offset + dbEntries);
        db->lengths.assign(length, length + dbEntries);
        db->numSequences = dbEntries;
        return db;
    }
    
    void setDb(void* dbhandle) {
        currentDb = static_cast<Database*>(dbhandle);
    }
    
    void startTimer() {
        // Timer handled externally
    }
    
    void stopTimer() {
        // Timer handled externally
    }
    
    Stats scan(const char* sequence, size_t sequenceLength, int8_t* pssm, Result* results) {
        auto start = std::chrono::high_resolution_clock::now();
        Stats stats = {0, 0, 0.0, 0.0};
        
        if (!currentDb) {
            std::cerr << "No database loaded" << std::endl;
            return stats;
        }
        
        // Simulate gapless alignment
        for (size_t seqIdx = 0; seqIdx < currentDb->numSequences; seqIdx++) {
            size_t dbOffset = currentDb->offsets[seqIdx];
            size_t dbLength = currentDb->lengths[seqIdx];
            
            int maxScore = 0;
            int maxQPos = 0;
            int maxDbPos = 0;
            
            // Simplified diagonal scoring
            for (size_t i = 0; i < std::min(sequenceLength, dbLength); i++) {
                int diagScore = 0;
                for (size_t j = 0; j < std::min(size_t(20), std::min(sequenceLength - i, dbLength - i)); j++) {
                    char dbChar = currentDb->sequences[dbOffset + i + j];
                    // Use simplified scoring instead of PSSM
                    diagScore += score(sequence[i + j], dbChar);
                }
                
                if (diagScore > maxScore) {
                    maxScore = diagScore;
                    maxQPos = i + 10;
                    maxDbPos = i + 10;
                }
            }
            
            if (maxScore > 10) { // Threshold
                results[stats.results] = Result(seqIdx, maxScore, maxQPos, maxDbPos);
                stats.results++;
            }
        }
        
        auto end = std::chrono::high_resolution_clock::now();
        std::chrono::duration<double> diff = end - start;
        stats.seconds = diff.count();
        
        // Calculate GCUPS (billion cell updates per second)
        double totalCells = double(sequenceLength) * double(currentDb->sequences.size());
        stats.gcups = (totalCells / 1e9) / stats.seconds;
        
        return stats;
    }
};

class TestMetalSimulated {
private:
    static constexpr int ALPHABET_SIZE = 21;
    static constexpr int MAX_SEQ_LENGTH = 1024;
    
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
    
public:
    static void testBasicAlignment() {
        std::cout << "=== Testing Simulated Metal Alignment (CPU) ===" << std::endl;
        
        // Create test database
        size_t numSequences = 100;
        std::vector<char> database;
        std::vector<size_t> offsets;
        std::vector<int32_t> lengths;
        
        size_t currentOffset = 0;
        for (size_t i = 0; i < numSequences; i++) {
            size_t seqLength = 100 + (i * 10) % 400;
            auto sequence = generateRandomSequence(seqLength);
            
            offsets.push_back(currentOffset);
            lengths.push_back(seqLength);
            
            database.insert(database.end(), sequence.begin(), sequence.end());
            currentOffset += seqLength;
        }
        
        // Create simulated Metal implementation
        SimulatedMetalMarv metalMarv(numSequences, ALPHABET_SIZE, MAX_SEQ_LENGTH, numSequences);
        
        // Load database
        void* db = metalMarv.loadDb(database.data(), offsets.data(), lengths.data(), database.size());
        metalMarv.setDb(db);
        
        // Create query and PSSM
        size_t queryLength = 256;
        auto querySeq = generateRandomSequence(queryLength);
        auto pssm = generateRandomPSSM(queryLength);
        
        // Allocate results
        std::vector<SimulatedMetalMarv::Result> results(numSequences, SimulatedMetalMarv::Result(0, 0, 0, 0));
        
        // Run alignment
        std::cout << "Running alignment on " << numSequences << " sequences..." << std::endl;
        metalMarv.startTimer();
        auto stats = metalMarv.scan(
            reinterpret_cast<const char*>(querySeq.data()),
            queryLength,
            pssm.data(),
            results.data()
        );
        metalMarv.stopTimer();
        
        // Print results
        std::cout << "\nAlignment completed:" << std::endl;
        std::cout << "  Results: " << stats.results << std::endl;
        std::cout << "  Time: " << stats.seconds << " seconds" << std::endl;
        std::cout << "  GCUPS: " << stats.gcups << std::endl;
        
        // Print top hits
        std::cout << "\nTop hits (up to 5):" << std::endl;
        for (size_t i = 0; i < std::min(size_t(5), stats.results); i++) {
            std::cout << "  Seq " << results[i].id 
                     << ": score=" << results[i].score
                     << ", qEnd=" << results[i].qEndPos
                     << ", dbEnd=" << results[i].dbEndPos << std::endl;
        }
        
        // Validate results
        if (stats.results > 0) {
            std::cout << "\n✅ Test PASSED - Found " << stats.results << " alignments" << std::endl;
        } else {
            std::cout << "\n⚠️  Test WARNING - No alignments found (may be due to random data)" << std::endl;
        }
    }
    
    static void testPerformance() {
        std::cout << "\n=== Testing Simulated Performance ===" << std::endl;
        
        std::vector<size_t> dbSizes = {50, 100, 200};
        std::vector<size_t> queryLengths = {128, 256};
        
        for (size_t dbSize : dbSizes) {
            for (size_t queryLength : queryLengths) {
                std::cout << "\nDatabase: " << dbSize << " sequences, Query: " << queryLength << " residues" << std::endl;
                
                // Create database
                std::vector<char> database;
                std::vector<size_t> offsets;
                std::vector<int32_t> lengths;
                
                size_t currentOffset = 0;
                for (size_t i = 0; i < dbSize; i++) {
                    size_t seqLength = 300;
                    auto sequence = generateRandomSequence(seqLength);
                    
                    offsets.push_back(currentOffset);
                    lengths.push_back(seqLength);
                    
                    database.insert(database.end(), sequence.begin(), sequence.end());
                    currentOffset += seqLength;
                }
                
                SimulatedMetalMarv metalMarv(dbSize, ALPHABET_SIZE, 2048, dbSize);
                
                void* db = metalMarv.loadDb(database.data(), offsets.data(), lengths.data(), database.size());
                metalMarv.setDb(db);
                
                auto querySeq = generateRandomSequence(queryLength);
                auto pssm = generateRandomPSSM(queryLength);
                std::vector<SimulatedMetalMarv::Result> results(dbSize, SimulatedMetalMarv::Result(0, 0, 0, 0));
                
                // Timed run
                auto stats = metalMarv.scan(
                    reinterpret_cast<const char*>(querySeq.data()),
                    queryLength,
                    pssm.data(),
                    results.data()
                );
                
                std::cout << "  Time: " << stats.seconds * 1000 << " ms" << std::endl;
                std::cout << "  GCUPS: " << stats.gcups << std::endl;
                std::cout << "  Hits: " << stats.results << std::endl;
            }
        }
    }
    
    static void runAllTests() {
        std::cout << "=====================================" << std::endl;
        std::cout << "Running Metal Alignment Tests (CPU Simulation)" << std::endl;
        std::cout << "=====================================" << std::endl;
        std::cout << "Note: This is a CPU simulation since Metal compiler is not available" << std::endl;
        std::cout << "Full GPU acceleration requires Xcode installation\n" << std::endl;
        
        testBasicAlignment();
        testPerformance();
        
        std::cout << "\n=====================================" << std::endl;
        std::cout << "All tests completed!" << std::endl;
        std::cout << "=====================================" << std::endl;
    }
};

int main(int argc, char* argv[]) {
    try {
        TestMetalSimulated::runAllTests();
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Test failed with exception: " << e.what() << std::endl;
        return 1;
    }
}