#import <Metal/Metal.h>
#import <Foundation/Foundation.h>
#import <iostream>
#import <unordered_map>
#import <string>
#import <algorithm>

class MetalKernelManager {
private:
    id<MTLDevice> device;
    id<MTLLibrary> defaultLibrary;
    std::unordered_map<std::string, id<MTLComputePipelineState>> kernelCache;
    
public:
    MetalKernelManager(id<MTLDevice> dev) : device(dev) {
        [device retain];
        loadDefaultLibrary();
    }
    
    ~MetalKernelManager() {
        for (auto& pair : kernelCache) {
            [pair.second release];
        }
        [defaultLibrary release];
        [device release];
    }
    
    void loadDefaultLibrary() {
        NSError* error = nil;
        
        // Try multiple paths for the metallib
        NSArray* searchPaths = @[
            @"./default.metallib",
            @"../default.metallib",
            @"lib/libmetal/default.metallib",
            @"/usr/local/lib/mmseqs/default.metallib",
            [[NSBundle mainBundle] pathForResource:@"default" ofType:@"metallib"]
        ];
        
        for (NSString* path in searchPaths) {
            if (path && [[NSFileManager defaultManager] fileExistsAtPath:path]) {
                NSURL* url = [NSURL fileURLWithPath:path];
                defaultLibrary = [device newLibraryWithURL:url error:&error];
                if (defaultLibrary) {
                    std::cout << "Loaded Metal library from: " << [path UTF8String] << std::endl;
                    break;
                }
            }
        }
        
        if (!defaultLibrary) {
            std::cerr << "Warning: Could not load pre-compiled Metal library" << std::endl;
            compileFromSource();
        }
    }
    
    void compileFromSource() {
        NSError* error = nil;
        
        // Embedded minimal kernel source for fallback
        NSString* source = @R"(
            #include <metal_stdlib>
            using namespace metal;
            
            kernel void fallback_kernel(
                device float* output [[buffer(0)]],
                uint gid [[thread_position_in_grid]]
            ) {
                output[gid] = float(gid);
            }
        )";
        
        MTLCompileOptions* options = [[MTLCompileOptions alloc] init];
        options.languageVersion = MTLLanguageVersion3_0;
        
        defaultLibrary = [device newLibraryWithSource:source options:options error:&error];
        [options release];
        
        if (!defaultLibrary) {
            throw std::runtime_error("Failed to compile Metal kernels from source");
        }
    }
    
    id<MTLComputePipelineState> getKernel(const std::string& name) {
        // Check cache first
        auto it = kernelCache.find(name);
        if (it != kernelCache.end()) {
            return it->second;
        }
        
        // Try to compile kernel
        NSString* kernelName = [NSString stringWithUTF8String:name.c_str()];
        id<MTLFunction> function = [defaultLibrary newFunctionWithName:kernelName];
        
        if (!function) {
            std::cerr << "Kernel not found: " << name << std::endl;
            return nil;
        }
        
        NSError* error = nil;
        id<MTLComputePipelineState> pipeline = [device newComputePipelineStateWithFunction:function 
                                                                                      error:&error];
        [function release];
        
        if (!pipeline) {
            std::cerr << "Failed to create pipeline for kernel: " << name << std::endl;
            return nil;
        }
        
        kernelCache[name] = pipeline;
        [pipeline retain];
        
        return pipeline;
    }
    
    NSUInteger getOptimalThreadgroupSize(id<MTLComputePipelineState> pipeline, NSUInteger dataSize) {
        NSUInteger maxThreads = pipeline.maxTotalThreadsPerThreadgroup;
        NSUInteger threadWidth = pipeline.threadExecutionWidth;
        
        // Use thread execution width as base (usually 32 on Apple Silicon)
        NSUInteger optimal = threadWidth;
        
        // Adjust based on data size
        while (optimal < maxThreads && optimal < dataSize) {
            optimal *= 2;
        }
        
        if (optimal > dataSize) {
            optimal = ((dataSize + threadWidth - 1) / threadWidth) * threadWidth;
        }
        
        return std::min(optimal, maxThreads);
    }
};