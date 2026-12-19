/* @file f5cmisc_metal.h
**
** Apple Metal replacement for f5cmisc.cuh: lets f5c.cu be compiled as plain C++ (make metal=1).
** The small subset of the CUDA runtime API used by f5c.cu is implemented on top of Metal in
** f5c_metal.mm. On Apple silicon, CPU and GPU share memory, so "device" pointers are plain
** CPU pointers into shared MTLBuffers and cudaMemcpy is a memcpy.
** @@
******************************************************************************/

#ifndef F5CMISC_METAL_H
#define F5CMISC_METAL_H

#include <stdint.h>
#include <stddef.h>
#include "error.h"

/* same options as f5cmisc.cuh */
#define CUDA_DEBUG 1
#define CPU_GPU_PROC 1
#define WARP_HACK 1
#define BLOCK_LEN_READS 1
#define BLOCK_LEN_BANDWIDTH 128
#define ALIGN_KERNEL_FLOAT 1
#define BLOCK_LEN_NUMBAND 16
#define BLOCK_LEN_READS2 16
#define AVG_EVENTS_PER_KMER (core->opt.cuda_avg_events_per_kmer)
#define AVG_EVENTS_PER_KMER_GPU_THRESH (core->opt.cuda_max_avg_events_per_kmer)
#define TEGRA_MEM_FACTOR 0.7f
#define MEM_FACTOR 0.9f
#define REVERSAL_ON_CPU 1 //align.metal relies on this

/* CUDA runtime API subset, implemented in f5c_metal.mm */
typedef int cudaError_t;
#define cudaSuccess 0
#define cudaErrorLaunchTimeout 6
enum cudaMemcpyKind { cudaMemcpyHostToDevice, cudaMemcpyDeviceToHost };
struct dim3 {
    unsigned x, y, z;
    dim3(unsigned x_ = 1, unsigned y_ = 1, unsigned z_ = 1) : x(x_), y(y_), z(z_) {}
};
typedef struct { char name[256]; int integrated; } cudaDeviceProp;

cudaError_t cudaGetDeviceCount(int* count);
cudaError_t cudaGetDeviceProperties(cudaDeviceProp* prop, int device);
cudaError_t cudaSetDevice(int device);
cudaError_t cudaGetDevice(int* device);
cudaError_t cudaMalloc(void** ptr, size_t size);
cudaError_t cudaFree(void* ptr);
cudaError_t cudaMemcpy(void* dst, const void* src, size_t size, enum cudaMemcpyKind kind);
cudaError_t cudaMemset(void* ptr, int value, size_t size);
cudaError_t cudaMemGetInfo(uint64_t* free_mem, uint64_t* total);
cudaError_t cudaDeviceSynchronize(void);
cudaError_t cudaGetLastError(void);
const char* cudaGetErrorString(cudaError_t code);

/* kernel launches (synchronous), same arguments as the CUDA kernels in align.cu */
void align_kernel_pre_2d_metal(dim3 grid, dim3 block, char* read,
    int32_t* read_len, ptr_t* read_ptr,
    int32_t* n_events, ptr_t* event_ptr, model_t* models, uint32_t kmer_size,
    int32_t n_bam_rec, model_t* model_kmer_caches, float* bands1, uint8_t* trace1, EventKmerPair* band_lower_left1);

void align_kernel_core_2d_shm_metal(dim3 grid, dim3 block, int32_t* read_len, ptr_t* read_ptr,
    event_t* event_table, int32_t* n_events1, ptr_t* event_ptr,
    scalings_t* scalings, int32_t n_bam_rec, model_t* model_kmer_caches, uint32_t kmer_size,
    float* band, uint8_t* traces, EventKmerPair* band_lower_lefts);

void align_kernel_post_metal(dim3 grid, dim3 block, AlignedPair* event_align_pairs,
    int32_t* n_event_align_pairs,
    int32_t* read_len, ptr_t* read_ptr,
    event_t* event_table, int32_t* n_events, ptr_t* event_ptr,
    scalings_t* scalings, int32_t n_bam_rec, model_t* model_kmer_caches, uint32_t kmer_size,
    float* bands1, uint8_t* trace1, EventKmerPair* band_lower_left1);

#define CUDA_CHK()                                                             \
    { gpu_assert(__FILE__, __LINE__); }

static inline void gpu_assert(const char* file, uint64_t line) {
    cudaError_t code = cudaGetLastError();
    if (code != cudaSuccess) {
        fprintf(stderr, "[%s::ERROR]\033[1;31m Metal error: %s \n in file : %s line number : %lu\033[0m\n",
                __func__, cudaGetErrorString(code), file, (unsigned long)line);
        exit(-1);
    }
}

static inline int32_t cuda_exists() {
    int32_t nDevices = 0;
    cudaGetDeviceCount(&nDevices);
    if (nDevices <= 0) {
        fprintf(stderr, "[%s::ERROR]\033[1;31m Could not find a Metal GPU. "
                        "Run with --disable-cuda=yes to run on the CPU\033[0m\n", __func__);
        exit(1);
    }
    return nDevices;
}

static inline uint64_t cuda_freemem(int32_t devicenum) {
    uint64_t freemem, total;
    cudaMemGetInfo(&freemem, &total);
    CUDA_CHK();
    fprintf(stderr, "[%s] %.2f GB free of total %.2f GB GPU memory\n", __func__,
            freemem / double(1024 * 1024 * 1024),
            total / double(1024 * 1024 * 1024));
    return freemem;
}

/* unified memory: reported as integrated so that f5c.cu applies TEGRA_MEM_FACTOR */
static inline uint64_t tegra_freemem(int32_t devicenum) {
    return cuda_freemem(devicenum);
}

#endif
