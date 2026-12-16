#pragma once

// The GPU code is written against the CUDA runtime API. A HIP build (AMD GPUs, -DQGPU_BACKEND=hip)
// maps the CUDA names used in this code base to their HIP equivalents here.

#if defined(QGPU_BACKEND_HIP)

#include <hip/hip_runtime.h>

using cudaError_t = hipError_t;

#define cudaSuccess hipSuccess

#define cudaMalloc hipMalloc
#define cudaFree hipFree
#define cudaMemset hipMemset
#define cudaMemsetAsync hipMemsetAsync
#define cudaMemcpy hipMemcpy
#define cudaMemcpyHostToDevice hipMemcpyHostToDevice
#define cudaMemcpyDeviceToHost hipMemcpyDeviceToHost
#define cudaMemcpyDeviceToDevice hipMemcpyDeviceToDevice

#define cudaGetLastError hipGetLastError
#define cudaGetErrorString hipGetErrorString
#define cudaDeviceSynchronize hipDeviceSynchronize

#define cudaGetDevice hipGetDevice
#define cudaSetDevice hipSetDevice
#define cudaGetDeviceCount hipGetDeviceCount
#define cudaDeviceGetAttribute hipDeviceGetAttribute
#define cudaDevAttrMultiProcessorCount hipDeviceAttributeMultiprocessorCount
#define cudaDevAttrCooperativeLaunch hipDeviceAttributeCooperativeLaunch

#define cudaLaunchCooperativeKernel hipLaunchCooperativeKernel
#define cudaOccupancyMaxActiveBlocksPerMultiprocessor hipOccupancyMaxActiveBlocksPerMultiprocessor

#else

#include <cuda_runtime.h>

#endif

// True while a GPU compiler (nvcc or hipcc/clang in HIP mode) compiles the translation unit.
#if defined(__CUDACC__) || defined(__HIPCC__)
#define QGPU_GPU_COMPILER 1
#endif
