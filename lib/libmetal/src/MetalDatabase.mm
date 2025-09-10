#import <Metal/Metal.h>
#import <Foundation/Foundation.h>
#import <vector>
#import <iostream>

class MetalDatabase {
private:
    id<MTLDevice> device;
    id<MTLBuffer> sequenceBuffer;
    id<MTLBuffer> offsetBuffer;
    id<MTLBuffer> lengthBuffer;
    id<MTLBuffer> headerBuffer;
    
    size_t numSequences;
    size_t totalSize;
    size_t maxSequenceLength;
    
public:
    MetalDatabase(id<MTLDevice> dev) : device(dev), numSequences(0), totalSize(0), maxSequenceLength(0) {
        [device retain];
    }
    
    ~MetalDatabase() {
        [sequenceBuffer release];
        [offsetBuffer release];
        [lengthBuffer release];
        [headerBuffer release];
        [device release];
    }
    
    bool loadFromMemory(const char* sequences, const size_t* offsets, 
                       const uint32_t* lengths, size_t numSeqs, size_t totalBytes) {
        numSequences = numSeqs;
        totalSize = totalBytes;
        
        // Find max sequence length
        maxSequenceLength = 0;
        for (size_t i = 0; i < numSequences; i++) {
            if (lengths[i] > maxSequenceLength) {
                maxSequenceLength = lengths[i];
            }
        }
        
        // Create Metal buffers with shared storage mode for CPU-GPU sharing
        sequenceBuffer = [device newBufferWithBytes:sequences 
                                              length:totalSize 
                                             options:MTLResourceStorageModeShared];
        
        offsetBuffer = [device newBufferWithBytes:offsets 
                                            length:numSequences * sizeof(size_t) 
                                           options:MTLResourceStorageModeShared];
        
        lengthBuffer = [device newBufferWithBytes:lengths 
                                            length:numSequences * sizeof(uint32_t) 
                                           options:MTLResourceStorageModeShared];
        
        if (!sequenceBuffer || !offsetBuffer || !lengthBuffer) {
            std::cerr << "Failed to create Metal buffers for database" << std::endl;
            return false;
        }
        
        [sequenceBuffer retain];
        [offsetBuffer retain];
        [lengthBuffer retain];
        
        std::cout << "Loaded database with " << numSequences << " sequences, "
                  << "total size: " << totalSize << " bytes, "
                  << "max length: " << maxSequenceLength << std::endl;
        
        return true;
    }
    
    id<MTLBuffer> getSequenceBuffer() const { return sequenceBuffer; }
    id<MTLBuffer> getOffsetBuffer() const { return offsetBuffer; }
    id<MTLBuffer> getLengthBuffer() const { return lengthBuffer; }
    
    size_t getNumSequences() const { return numSequences; }
    size_t getTotalSize() const { return totalSize; }
    size_t getMaxSequenceLength() const { return maxSequenceLength; }
    
    // Batch loading for efficient GPU processing
    struct Batch {
        size_t startIdx;
        size_t endIdx;
        size_t maxLength;
    };
    
    std::vector<Batch> createBatches(size_t batchSize) const {
        std::vector<Batch> batches;
        uint32_t* lengths = (uint32_t*)[lengthBuffer contents];
        
        size_t currentBatch = 0;
        size_t currentMaxLength = 0;
        
        for (size_t i = 0; i < numSequences; i++) {
            currentMaxLength = std::max(currentMaxLength, (size_t)lengths[i]);
            
            if ((i - currentBatch + 1) >= batchSize || i == numSequences - 1) {
                batches.push_back({currentBatch, i + 1, currentMaxLength});
                currentBatch = i + 1;
                currentMaxLength = 0;
            }
        }
        
        return batches;
    }
};