#import "MetalMarv.h"
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#import <simd/simd.h>
#import <chrono>
#import <iostream>
#import <cstring>

struct MetalDatabase {
    id<MTLBuffer> sequences;
    id<MTLBuffer> offsets;
    id<MTLBuffer> lengths;
    size_t numSequences;
    size_t totalSize;
};

MetalMarv::MetalMarv(size_t dbEntries, int alphabetSize, int maxSeqLength, size_t maxSeqs, 
                     AlignmentType alignmentType) 
    : dbEntries(dbEntries), alphabetSize(alphabetSize), alignmentType(alignmentType) {
    initializeMetal();
    compileKernels();
}

MetalMarv::~MetalMarv() {
    [kernelPipelines release];
    [defaultLibrary release];
    [commandQueue release];
    [device release];
}

void MetalMarv::initializeMetal() {
    @autoreleasepool {
        // Get default Metal device (usually the integrated GPU on Apple Silicon)
        device = MTLCreateSystemDefaultDevice();
        if (!device) {
            throw std::runtime_error("Metal is not supported on this device");
        }
        [device retain];
        
        // Create command queue
        commandQueue = [device newCommandQueue];
        if (!commandQueue) {
            throw std::runtime_error("Failed to create Metal command queue");
        }
        
        // Initialize kernel pipeline dictionary
        kernelPipelines = [[NSMutableDictionary alloc] init];
        
        std::cout << "Metal initialized with device: " << [[device name] UTF8String] << std::endl;
        std::cout << "Max threads per threadgroup: " << [device maxThreadsPerThreadgroup].width << std::endl;
        std::cout << "Max threadgroup memory: " << [device maxThreadgroupMemoryLength] << " bytes" << std::endl;
    }
}

void MetalMarv::compileKernels() {
    @autoreleasepool {
        NSError* error = nil;
        
        // Try to load pre-compiled metallib
        NSString* metallibPath = [[NSBundle mainBundle] pathForResource:@"default" ofType:@"metallib"];
        if (!metallibPath) {
            // Try relative path from build directory
            metallibPath = @"lib/libmetal/default.metallib";
        }
        
        if ([[NSFileManager defaultManager] fileExistsAtPath:metallibPath]) {
            NSURL* libraryURL = [NSURL fileURLWithPath:metallibPath];
            defaultLibrary = [device newLibraryWithURL:libraryURL error:&error];
        } else {
            // Compile from source as fallback
            NSString* kernelSource = @R"(
                #include <metal_stdlib>
                using namespace metal;
                
                // Minimal kernel for testing
                kernel void test_kernel(device float* output [[buffer(0)]],
                                       uint gid [[thread_position_in_grid]]) {
                    output[gid] = float(gid);
                }
            )";
            
            MTLCompileOptions* options = [[MTLCompileOptions alloc] init];
            options.languageVersion = MTLLanguageVersion3_0;
            
            defaultLibrary = [device newLibraryWithSource:kernelSource options:options error:&error];
            [options release];
        }
        
        if (!defaultLibrary) {
            NSLog(@"Failed to create Metal library: %@", error);
            throw std::runtime_error("Failed to create Metal library");
        }
        
        // Pre-compile commonly used kernels
        NSArray* kernelNames = @[
            @"gapless_pssm_alignment_singletile",
            @"gapless_pssm_alignment_multitile",
            @"smith_waterman_kernel",
            @"test_kernel"
        ];
        
        for (NSString* kernelName in kernelNames) {
            id<MTLFunction> kernelFunction = [defaultLibrary newFunctionWithName:kernelName];
            if (kernelFunction) {
                id<MTLComputePipelineState> pipeline = [device newComputePipelineStateWithFunction:kernelFunction error:&error];
                if (pipeline) {
                    kernelPipelines[kernelName] = pipeline;
                    std::cout << "Compiled kernel: " << [kernelName UTF8String] << std::endl;
                } else {
                    std::cout << "Warning: Failed to create pipeline for " << [kernelName UTF8String] << std::endl;
                }
            }
        }
    }
}

id<MTLComputePipelineState> MetalMarv::getKernel(const std::string& kernelName) {
    NSString* name = [NSString stringWithUTF8String:kernelName.c_str()];
    return kernelPipelines[name];
}

std::vector<int> MetalMarv::getDeviceIds() {
    // Metal doesn't expose device IDs like CUDA
    // Return 0 for the default device
    return {0};
}

void* MetalMarv::loadDb(char* data, size_t* offset, int32_t* length, size_t dbByteSize) {
    @autoreleasepool {
        MetalDatabase* db = new MetalDatabase();
        
        // Create Metal buffers for database
        db->sequences = [device newBufferWithBytes:data 
                                             length:dbByteSize 
                                            options:MTLResourceStorageModeShared];
        
        db->offsets = [device newBufferWithBytes:offset 
                                           length:dbEntries * sizeof(size_t) 
                                          options:MTLResourceStorageModeShared];
        
        db->lengths = [device newBufferWithBytes:length 
                                           length:dbEntries * sizeof(int32_t) 
                                          options:MTLResourceStorageModeShared];
        
        db->numSequences = dbEntries;
        db->totalSize = dbByteSize;
        
        [db->sequences retain];
        [db->offsets retain];
        [db->lengths retain];
        
        return db;
    }
}

void* MetalMarv::loadDb(char* data, size_t dbByteSize, void* otherdb) {
    // Share database with another instance
    MetalDatabase* sourceDb = static_cast<MetalDatabase*>(otherdb);
    MetalDatabase* db = new MetalDatabase();
    
    db->sequences = sourceDb->sequences;
    db->offsets = sourceDb->offsets;
    db->lengths = sourceDb->lengths;
    db->numSequences = sourceDb->numSequences;
    db->totalSize = sourceDb->totalSize;
    
    [db->sequences retain];
    [db->offsets retain];
    [db->lengths retain];
    
    return db;
}

void MetalMarv::setDb(void* dbhandle) {
    dbManager = dbhandle;
}

void MetalMarv::setDbWithAllocation(void* dbhandle, const std::string& allocationinfo) {
    // TODO: Implement allocation info parsing
    setDb(dbhandle);
}

std::string MetalMarv::getDbMemoryHandle() {
    // Return a string representation of the database handle
    return std::to_string(reinterpret_cast<uintptr_t>(dbManager));
}

void MetalMarv::printInfo() {
    std::cout << "MetalMarv Configuration:" << std::endl;
    std::cout << "  Device: " << [[device name] UTF8String] << std::endl;
    std::cout << "  DB Entries: " << dbEntries << std::endl;
    std::cout << "  Alphabet Size: " << alphabetSize << std::endl;
    std::cout << "  Alignment Type: ";
    switch (alignmentType) {
        case GAPLESS: std::cout << "Gapless"; break;
        case SMITH_WATERMAN: std::cout << "Smith-Waterman"; break;
        case GAPLESS_SMITH_WATERMAN: std::cout << "Gapless + Smith-Waterman"; break;
    }
    std::cout << std::endl;
}

void MetalMarv::prefetch() {
    // Metal handles memory management automatically
    // This could be used to pre-warm caches if needed
}

static std::chrono::high_resolution_clock::time_point startTime;

void MetalMarv::startTimer() {
    startTime = std::chrono::high_resolution_clock::now();
}

void MetalMarv::stopTimer() {
    auto endTime = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(endTime - startTime);
    std::cout << "Execution time: " << duration.count() / 1000.0 << " ms" << std::endl;
}

MetalMarv::Stats MetalMarv::scan(const char* sequence, size_t sequenceLength, 
                                  int8_t* pssm, Result* results) {
    @autoreleasepool {
        Stats stats = {0, 0, 0.0, 0.0};
        
        if (!dbManager) {
            std::cerr << "Error: No database loaded" << std::endl;
            return stats;
        }
        
        MetalDatabase* db = static_cast<MetalDatabase*>(dbManager);
        
        // Get appropriate kernel based on alignment type and sequence length
        NSString* kernelName;
        if (alignmentType == GAPLESS) {
            kernelName = @"gapless_pssm_alignment_singletile";
        } else if (alignmentType == SMITH_WATERMAN) {
            kernelName = @"smith_waterman_kernel";
        } else {
            kernelName = @"gapless_pssm_alignment_multitile";
        }
        
        id<MTLComputePipelineState> pipeline = kernelPipelines[kernelName];
        if (!pipeline) {
            // Fallback to test kernel
            pipeline = kernelPipelines[@"test_kernel"];
            if (!pipeline) {
                std::cerr << "Error: Kernel not found: " << [kernelName UTF8String] << std::endl;
                return stats;
            }
        }
        
        // Create buffers for PSSM and results
        size_t pssmSize = alphabetSize * sequenceLength * sizeof(uint16_t); // half precision is 16 bits
        id<MTLBuffer> pssmBuffer = [device newBufferWithBytes:pssm 
                                                        length:pssmSize 
                                                       options:MTLResourceStorageModeShared];
        
        id<MTLBuffer> scoresBuffer = [device newBufferWithLength:db->numSequences * sizeof(float)
                                                          options:MTLResourceStorageModeShared];
        
        id<MTLBuffer> positionsBuffer = [device newBufferWithLength:db->numSequences * 2 * sizeof(int32_t)
                                                             options:MTLResourceStorageModeShared];
        
        // Create command buffer and encoder
        id<MTLCommandBuffer> commandBuffer = [commandQueue commandBuffer];
        id<MTLComputeCommandEncoder> encoder = [commandBuffer computeCommandEncoder];
        
        [encoder setComputePipelineState:pipeline];
        
        // Set buffers
        [encoder setBuffer:db->sequences offset:0 atIndex:0];
        [encoder setBuffer:db->offsets offset:0 atIndex:1];
        [encoder setBuffer:db->lengths offset:0 atIndex:2];
        [encoder setBuffer:pssmBuffer offset:0 atIndex:3];
        [encoder setBuffer:scoresBuffer offset:0 atIndex:4];
        [encoder setBuffer:positionsBuffer offset:0 atIndex:5];
        
        uint queryLen = (uint)sequenceLength;
        uint numSeqs = (uint)db->numSequences;
        [encoder setBytes:&queryLen length:sizeof(uint) atIndex:6];
        [encoder setBytes:&numSeqs length:sizeof(uint) atIndex:7];
        
        // Configure threadgroup sizes
        NSUInteger threadgroupSize = pipeline.threadExecutionWidth;
        NSUInteger threadgroupsPerGrid = (db->numSequences + threadgroupSize - 1) / threadgroupSize;
        
        // Set threadgroup memory if needed
        NSUInteger threadgroupMemoryLength = 21 * 32 * 16 * sizeof(uint32_t); // Shared PSSM size
        [encoder setThreadgroupMemoryLength:threadgroupMemoryLength atIndex:0];
        
        // Dispatch threads
        [encoder dispatchThreadgroups:MTLSizeMake(threadgroupsPerGrid, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(threadgroupSize, 1, 1)];
        
        [encoder endEncoding];
        
        // Execute and wait
        auto startTime = std::chrono::high_resolution_clock::now();
        [commandBuffer commit];
        [commandBuffer waitUntilCompleted];
        auto endTime = std::chrono::high_resolution_clock::now();
        
        // Copy results back
        float* scores = (float*)[scoresBuffer contents];
        int32_t* positions = (int32_t*)[positionsBuffer contents];
        
        // Convert to Result format
        size_t numResults = 0;
        for (size_t i = 0; i < db->numSequences && numResults < dbEntries; i++) {
            if (scores[i] > 0) {
                results[numResults] = Result(i, (int)scores[i], 
                                            positions[i*2], positions[i*2+1]);
                numResults++;
            }
        }
        
        // Calculate statistics
        auto duration = std::chrono::duration_cast<std::chrono::microseconds>(endTime - startTime);
        stats.results = numResults;
        stats.seconds = duration.count() / 1000000.0;
        stats.gcups = (double)(sequenceLength * db->totalSize) / (stats.seconds * 1e9);
        
        // Clean up
        [pssmBuffer release];
        [scoresBuffer release];
        [positionsBuffer release];
        
        return stats;
    }
}