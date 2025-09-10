#ifndef METAL_MARV_H
#define METAL_MARV_H

#import <Metal/Metal.h>
#import <vector>
#import <string>

class MetalMarv {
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

    MetalMarv(size_t dbEntries, int alphabetSize, int maxSeqLength, size_t maxSeqs, 
              AlignmentType alignmentType = AlignmentType::GAPLESS);
    ~MetalMarv();

    static std::vector<int> getDeviceIds();
    void* loadDb(char* data, size_t* offset, int32_t* length, size_t dbByteSize);
    void* loadDb(char* data, size_t dbByteSize, void* otherdb);
    void setDb(void* dbhandle);
    void setDbWithAllocation(void* dbhandle, const std::string& allocationinfo);
    std::string getDbMemoryHandle();

    void printInfo();
    void prefetch();

    void startTimer();
    void stopTimer();

    Stats scan(const char* sequence, size_t sequenceLength, int8_t* pssm, Result* results);

private:
    size_t dbEntries;
    int alphabetSize;
    AlignmentType alignmentType;
    
    id<MTLDevice> device;
    id<MTLCommandQueue> commandQueue;
    id<MTLLibrary> defaultLibrary;
    NSMutableDictionary<NSString*, id<MTLComputePipelineState>>* kernelPipelines;
    
    void* dbManager;
    
    void initializeMetal();
    void compileKernels();
    id<MTLComputePipelineState> getKernel(const std::string& kernelName);
};

#endif // METAL_MARV_H