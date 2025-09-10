#import <Metal/Metal.h>
#import <Foundation/Foundation.h>
#import <vector>
#import <unordered_map>
#import <iostream>

class MetalMemoryManager {
private:
    id<MTLDevice> device;
    std::unordered_map<void*, id<MTLBuffer>> bufferMap;
    std::vector<id<MTLBuffer>> bufferPool;
    size_t totalAllocated;
    size_t maxMemory;
    
public:
    MetalMemoryManager(id<MTLDevice> dev) : device(dev), totalAllocated(0) {
        [device retain];
        // Set max memory to 75% of available memory
        maxMemory = [device recommendedMaxWorkingSetSize] * 0.75;
    }
    
    ~MetalMemoryManager() {
        for (auto& pair : bufferMap) {
            [pair.second release];
        }
        for (auto& buffer : bufferPool) {
            [buffer release];
        }
        [device release];
    }
    
    id<MTLBuffer> allocateBuffer(size_t size, MTLResourceOptions options = MTLResourceStorageModeShared) {
        // Try to reuse from pool
        for (auto it = bufferPool.begin(); it != bufferPool.end(); ++it) {
            if ([*it length] >= size) {
                id<MTLBuffer> buffer = *it;
                bufferPool.erase(it);
                return buffer;
            }
        }
        
        // Check memory limit
        if (totalAllocated + size > maxMemory) {
            std::cerr << "Warning: Exceeding recommended memory limit" << std::endl;
            cleanupUnusedBuffers();
        }
        
        // Allocate new buffer
        id<MTLBuffer> buffer = [device newBufferWithLength:size options:options];
        if (buffer) {
            totalAllocated += size;
            [buffer retain];
        }
        
        return buffer;
    }
    
    id<MTLBuffer> allocateBufferWithData(const void* data, size_t size, 
                                         MTLResourceOptions options = MTLResourceStorageModeShared) {
        id<MTLBuffer> buffer = [device newBufferWithBytes:data length:size options:options];
        if (buffer) {
            totalAllocated += size;
            [buffer retain];
            bufferMap[const_cast<void*>(data)] = buffer;
        }
        return buffer;
    }
    
    void releaseBuffer(id<MTLBuffer> buffer) {
        if (!buffer) return;
        
        // Add to pool for reuse
        if (bufferPool.size() < 10) { // Keep max 10 buffers in pool
            bufferPool.push_back(buffer);
        } else {
            totalAllocated -= [buffer length];
            [buffer release];
        }
    }
    
    void cleanupUnusedBuffers() {
        // Release pooled buffers
        for (auto& buffer : bufferPool) {
            totalAllocated -= [buffer length];
            [buffer release];
        }
        bufferPool.clear();
    }
    
    id<MTLBuffer> getBufferForPointer(void* ptr) {
        auto it = bufferMap.find(ptr);
        if (it != bufferMap.end()) {
            return it->second;
        }
        return nil;
    }
    
    size_t getTotalAllocated() const {
        return totalAllocated;
    }
    
    size_t getMaxMemory() const {
        return maxMemory;
    }
};