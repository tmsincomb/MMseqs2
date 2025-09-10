#ifndef METAL_CUDA_COMPAT_H
#define METAL_CUDA_COMPAT_H

// Metal Shading Language compatibility mappings for CUDA concepts

// Memory space qualifiers
#define METAL_KERNEL kernel
#define METAL_CONSTANT constant
#define METAL_DEVICE device  
#define METAL_THREADGROUP threadgroup

// Thread indexing mappings
// In Metal kernel functions, use these parameter attributes:
// uint tid [[thread_position_in_threadgroup]]     -> threadIdx.x
// uint gid [[thread_position_in_grid]]            -> threadIdx.x + blockIdx.x * blockDim.x  
// uint tg_id [[threadgroup_position_in_grid]]     -> blockIdx.x
// uint tg_size [[threads_per_threadgroup]]        -> blockDim.x
// uint grid_size [[threads_per_grid]]             -> gridDim.x * blockDim.x

// Synchronization
// __syncthreads() -> threadgroup_barrier(mem_flags::mem_threadgroup)

// Warp/SIMD operations
// __shfl_up_sync() -> simd_shuffle_up()
// __shfl_down_sync() -> simd_shuffle_down()
// __shfl_xor_sync() -> simd_shuffle_xor()
// __ballot_sync() -> simd_ballot()

// Math operations
// __half2 -> half2
// __hmul2() -> half2 * half2
// __hadd2() -> half2 + half2
// __hmax2() -> max(half2, half2)
// __float2half2_rn() -> half2()

// Shared memory
// __shared__ -> threadgroup
// extern __shared__ -> threadgroup with fixed size

// Launch configuration
// <<<gridDim, blockDim>>> -> dispatch_threads(threads_per_grid, threads_per_threadgroup)

// Type definitions for host code
#ifdef __OBJC__
#import <simd/simd.h>
typedef simd_half2 half2;
typedef simd_short2 short2;
typedef simd_int2 int2;
typedef simd_float2 float2;
typedef simd_float4 float4;
typedef simd_char4 char4;
#endif

// Helper macros for kernel definitions
#define METAL_FUNC static inline
#define METAL_HOST_DEVICE METAL_FUNC

// Grid-stride loop pattern
#define METAL_GRID_STRIDE_LOOP(i, n, tid, grid_size) \
    for (int i = tid; i < n; i += grid_size)

// Cooperative group equivalents
#define METAL_SIMD_SIZE 32  // Apple Silicon SIMD width
#define METAL_SIMD_GROUP thread_group<METAL_SIMD_SIZE>

#endif // METAL_CUDA_COMPAT_H