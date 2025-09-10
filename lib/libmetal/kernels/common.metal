#include <metal_stdlib>
#include <metal_simdgroup>
using namespace metal;

// Common types and constants
constant int BLOSUM62_SIZE = 21;
constant int MAX_QUERY_LENGTH = 8192;
constant int WARP_SIZE = 32;

// BLOSUM62 scoring matrix
constant short BLOSUM62[21][21] = {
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

// Helper functions
template<typename T>
inline T relu(T x) {
    return max(x, T(0));
}

template<typename T>
inline T max3(T a, T b, T c) {
    return max(max(a, b), c);
}

// Half2 operations
inline half2 add_relu(half2 a, half2 b) {
    return max(a + b, half2(0.0h));
}

inline half2 max3_half2(half2 a, half2 b, half2 c) {
    return max(max(a, b), c);
}

// Shared memory structure for PSSM
struct SharedPSSM {
    threadgroup half2* data[21];
    
    void init(threadgroup half2* base, int stride) {
        for (int i = 0; i < 21; ++i) {
            data[i] = base + i * stride;
        }
    }
};

// Result structure
struct AlignmentResult {
    uint id;
    int score;
    int qEndPos;
    int dbEndPos;
};

// Database entry structure  
struct DBEntry {
    uint offset;
    uint length;
};

// SIMD group operations wrapper
template<typename T>
inline T simd_shuffle_up(T value, uint delta) {
    return simd_shuffle_up(value, delta);
}

template<typename T>
inline T simd_shuffle_down(T value, uint delta) {
    return simd_shuffle_down(value, delta);
}

template<typename T>
inline T simd_broadcast(T value, uint lane) {
    return simd_broadcast(value, lane);
}

// Memory fence operations
inline void threadgroup_barrier_sync() {
    threadgroup_barrier(mem_flags::mem_threadgroup);
}

inline void simdgroup_barrier_sync() {
    simdgroup_barrier(mem_flags::mem_threadgroup);
}