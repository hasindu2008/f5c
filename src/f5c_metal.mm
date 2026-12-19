/* @file f5c_metal.mm
**
** Apple Metal backend (make metal=1): implements the CUDA runtime subset declared in
** f5cmisc_metal.h and launches the kernels of align.metal (embedded at build time).
** @@
******************************************************************************/

#import <Foundation/Foundation.h>
#import <Metal/Metal.h>

#include <stdio.h>
#include <string.h>
#include <mutex>
#include <string>
#include <vector>

#include "f5c.h"
#include "f5cmisc_metal.h"

// the structs are redeclared in align.metal
static_assert(sizeof(event_t) == 24 && sizeof(model_t) == 12 && sizeof(scalings_t) == 16 &&
              sizeof(EventKmerPair) == 8 && sizeof(AlignedPair) == 8 && sizeof(ptr_t) == 8,
              "update the struct definitions in align.metal");
static_assert(ALN_BANDWIDTH == 100, "update ALN_BANDWIDTH in align.metal");

static const char* align_metal_src =
#include "align_metal.inc"
;

typedef struct {
    char* base;
    size_t size;
    id<MTLBuffer> buf;
} metal_alloc_t;

static id<MTLDevice> device;
static id<MTLCommandQueue> queue;
static id<MTLComputePipelineState> pre_pipe, core_pipe, post_pipe;
static std::vector<metal_alloc_t> allocs;
static std::mutex allocs_mutex;
static cudaError_t last_error = cudaSuccess;
static std::string last_error_str = "no error";

static cudaError_t set_error(const char* msg) {
    last_error = 1;
    last_error_str = msg;
    return last_error;
}

static id<MTLComputePipelineState> make_pipe(id<MTLLibrary> lib, const char* name) {
    NSError* err = nil;
    id<MTLFunction> f = [lib newFunctionWithName:[NSString stringWithUTF8String:name]];
    id<MTLComputePipelineState> p = f ? [device newComputePipelineStateWithFunction:f error:&err] : nil;
    if (!p) {
        ERROR("Could not create Metal pipeline %s: %s", name, err ? [[err localizedDescription] UTF8String] : "function not found");
        exit(EXIT_FAILURE);
    }
    return p;
}

static int metal_init() {
    if (device) {
        return 1;
    }
    @autoreleasepool {
        device = MTLCreateSystemDefaultDevice();
        if (!device) {
            return 0;
        }
        queue = [device newCommandQueue];
        MTLCompileOptions* opts = [MTLCompileOptions new];
        // keep IEEE semantics (no fast-math) so that results match the CPU/CUDA float path
        if (@available(macOS 15.0, *)) {
            opts.mathMode = MTLMathModeSafe;
        } else {
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
            opts.fastMathEnabled = NO;
#pragma clang diagnostic pop
        }
        NSError* err = nil;
        id<MTLLibrary> lib = [device newLibraryWithSource:[NSString stringWithUTF8String:align_metal_src]
                                                  options:opts error:&err];
        if (!lib) {
            ERROR("Could not compile align.metal: %s", [[err localizedDescription] UTF8String]);
            exit(EXIT_FAILURE);
        }
        pre_pipe = make_pipe(lib, "align_kernel_pre_2d");
        core_pipe = make_pipe(lib, "align_kernel_core_2d_shm");
        post_pipe = make_pipe(lib, "align_kernel_post");
    }
    return 1;
}

cudaError_t cudaGetDeviceCount(int* count) {
    *count = metal_init() ? 1 : 0;
    return cudaSuccess;
}

cudaError_t cudaGetDeviceProperties(cudaDeviceProp* prop, int dev) {
    if (!metal_init()) {
        return set_error("no Metal device");
    }
    snprintf(prop->name, sizeof(prop->name), "%s", [[device name] UTF8String]);
    prop->integrated = [device hasUnifiedMemory] ? 1 : 0;
    return cudaSuccess;
}

cudaError_t cudaSetDevice(int dev) {
    if (dev != 0) {
        return set_error("only the default Metal device (id 0) is supported");
    }
    return metal_init() ? cudaSuccess : set_error("no Metal device");
}

cudaError_t cudaGetDevice(int* dev) {
    *dev = 0;
    return cudaSuccess;
}

cudaError_t cudaMalloc(void** ptr, size_t size) {
    id<MTLBuffer> buf = [device newBufferWithLength:(size ? size : 1) options:MTLResourceStorageModeShared];
    if (!buf) {
        *ptr = NULL;
        return set_error("Metal buffer allocation failed. Try a smaller --cuda-mem-frac");
    }
    std::lock_guard<std::mutex> lock(allocs_mutex);
    allocs.push_back({(char*)[buf contents], size, buf});
    *ptr = [buf contents];
    return cudaSuccess;
}

cudaError_t cudaFree(void* ptr) {
    std::lock_guard<std::mutex> lock(allocs_mutex);
    for (size_t i = 0; i < allocs.size(); i++) {
        if (allocs[i].base == ptr) {
            allocs.erase(allocs.begin() + i);
            break;
        }
    }
    return cudaSuccess;
}

// shared storage: device pointers are CPU-visible
cudaError_t cudaMemcpy(void* dst, const void* src, size_t size, enum cudaMemcpyKind kind) {
    memcpy(dst, src, size);
    return cudaSuccess;
}

cudaError_t cudaMemset(void* ptr, int value, size_t size) {
    memset(ptr, value, size);
    return cudaSuccess;
}

cudaError_t cudaMemGetInfo(uint64_t* free_mem, uint64_t* total) {
    *total = [device recommendedMaxWorkingSetSize];
    *free_mem = *total - [device currentAllocatedSize];
    // f5c.cu puts ~75% of its allocation into one buffer (bands), which must not exceed maxBufferLength
    if (*free_mem > [device maxBufferLength]) {
        *free_mem = [device maxBufferLength];
    }
    return cudaSuccess;
}

cudaError_t cudaDeviceSynchronize(void) {
    return cudaSuccess; // kernel launches below are synchronous
}

cudaError_t cudaGetLastError(void) {
    cudaError_t code = last_error;
    last_error = cudaSuccess;
    return code;
}

const char* cudaGetErrorString(cudaError_t code) {
    return last_error_str.c_str();
}

static void set_buf(id<MTLComputeCommandEncoder> enc, const void* p, int index) {
    std::lock_guard<std::mutex> lock(allocs_mutex);
    for (const metal_alloc_t& a : allocs) {
        if ((const char*)p >= a.base && (const char*)p < a.base + (a.size ? a.size : 1)) {
            [enc setBuffer:a.buf offset:(const char*)p - a.base atIndex:index];
            return;
        }
    }
    ERROR("%s", "Pointer passed to a Metal kernel was not allocated with cudaMalloc");
    exit(EXIT_FAILURE);
}

template <typename T>
static void set_val(id<MTLComputeCommandEncoder> enc, T v, int index) {
    [enc setBytes:&v length:sizeof(T) atIndex:index];
}

static void run(id<MTLComputePipelineState> pipe, MTLSize grid, MTLSize block,
                void (^bind)(id<MTLComputeCommandEncoder>)) {
    @autoreleasepool {
        id<MTLCommandBuffer> cb = [queue commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
        [enc setComputePipelineState:pipe];
        bind(enc);
        [enc dispatchThreadgroups:grid threadsPerThreadgroup:block];
        [enc endEncoding];
        [cb commit];
        [cb waitUntilCompleted];
        if ([cb status] == MTLCommandBufferStatusError) {
            set_error([[[cb error] localizedDescription] UTF8String]);
        }
    }
}

static MTLSize mtl_size(dim3 d) {
    return MTLSizeMake(d.x, d.y, d.z);
}

void align_kernel_pre_2d_metal(dim3 grid, dim3 block, char* read,
    int32_t* read_len, ptr_t* read_ptr,
    int32_t* n_events, ptr_t* event_ptr, model_t* models, uint32_t kmer_size,
    int32_t n_bam_rec, model_t* model_kmer_caches, float* bands1, uint8_t* trace1, EventKmerPair* band_lower_left1) {
    run(pre_pipe, mtl_size(grid), mtl_size(block), ^(id<MTLComputeCommandEncoder> enc) {
        set_buf(enc, read, 0);
        set_buf(enc, read_len, 1);
        set_buf(enc, read_ptr, 2);
        set_buf(enc, n_events, 3);
        set_buf(enc, event_ptr, 4);
        set_buf(enc, models, 5);
        set_val(enc, kmer_size, 6);
        set_val(enc, n_bam_rec, 7);
        set_buf(enc, model_kmer_caches, 8);
        set_buf(enc, bands1, 9);
        set_buf(enc, trace1, 10);
        set_buf(enc, band_lower_left1, 11);
    });
}

void align_kernel_core_2d_shm_metal(dim3 grid, dim3 block, int32_t* read_len, ptr_t* read_ptr,
    event_t* event_table, int32_t* n_events1, ptr_t* event_ptr,
    scalings_t* scalings, int32_t n_bam_rec, model_t* model_kmer_caches, uint32_t kmer_size,
    float* band, uint8_t* traces, EventKmerPair* band_lower_lefts) {
    // all threads of a threadgroup must reach the barriers in align.metal: exactly ALN_BANDWIDTH threads per read
    block.x = ALN_BANDWIDTH;
    run(core_pipe, mtl_size(grid), mtl_size(block), ^(id<MTLComputeCommandEncoder> enc) {
        set_buf(enc, read_len, 0);
        set_buf(enc, read_ptr, 1);
        set_buf(enc, event_table, 2);
        set_buf(enc, n_events1, 3);
        set_buf(enc, event_ptr, 4);
        set_buf(enc, scalings, 5);
        set_val(enc, n_bam_rec, 6);
        set_buf(enc, model_kmer_caches, 7);
        set_val(enc, kmer_size, 8);
        set_buf(enc, band, 9);
        set_buf(enc, traces, 10);
        set_buf(enc, band_lower_lefts, 11);
    });
}

void align_kernel_post_metal(dim3 grid, dim3 block, AlignedPair* event_align_pairs,
    int32_t* n_event_align_pairs,
    int32_t* read_len, ptr_t* read_ptr,
    event_t* event_table, int32_t* n_events, ptr_t* event_ptr,
    scalings_t* scalings, int32_t n_bam_rec, model_t* model_kmer_caches, uint32_t kmer_size,
    float* bands1, uint8_t* trace1, EventKmerPair* band_lower_left1) {
    run(post_pipe, mtl_size(grid), mtl_size(block), ^(id<MTLComputeCommandEncoder> enc) {
        set_buf(enc, event_align_pairs, 0);
        set_buf(enc, n_event_align_pairs, 1);
        set_buf(enc, read_len, 2);
        set_buf(enc, read_ptr, 3);
        set_buf(enc, event_table, 4);
        set_buf(enc, n_events, 5);
        set_buf(enc, event_ptr, 6);
        set_buf(enc, scalings, 7);
        set_val(enc, n_bam_rec, 8);
        set_buf(enc, model_kmer_caches, 9);
        set_val(enc, kmer_size, 10);
        set_buf(enc, bands1, 11);
        set_buf(enc, trace1, 12);
        set_buf(enc, band_lower_left1, 13);
    });
}
