#pragma once

#include "gpu_runtime_compat.h"

// Warp primitives for a logical warp of 32 lanes: threads [32k, 32k + 31] of a block, with
// lane = threadIdx.x & 31. All tile and cluster layouts in this code are built on that size.
//
// An NVIDIA warp is exactly one logical warp. An AMD wavefront has 64 lanes and holds two of them
// (lanes 0-31 and 32-63), so on HIP every primitive is restricted to the caller's half. The two
// halves of a wavefront are independent: one may return early while the other keeps running.
namespace warp32 {

constexpr int SIZE = 32;

// Value of `value` held by lane `src_lane` (0..31) of the caller's logical warp.
template <typename T>
__device__ __forceinline__ T shfl(T value, int src_lane) {
#if defined(QGPU_BACKEND_HIP)
    return __shfl(value, src_lane, SIZE);
#else
    return __shfl_sync(0xffffffffu, value, src_lane, SIZE);
#endif
}

// Value of `value` held by lane (lane + delta); lanes without such a lane get their own value back.
template <typename T>
__device__ __forceinline__ T shfl_down(T value, unsigned delta) {
#if defined(QGPU_BACKEND_HIP)
    return __shfl_down(value, delta, SIZE);
#else
    return __shfl_down_sync(0xffffffffu, value, delta, SIZE);
#endif
}

// True if `predicate` holds for any lane of the caller's logical warp.
__device__ __forceinline__ bool any(bool predicate) {
#if defined(QGPU_BACKEND_HIP)
    const unsigned long long votes = __ballot(predicate);
    const unsigned half_shift = __lane_id() & ~static_cast<unsigned>(SIZE - 1);
    return ((votes >> half_shift) & 0xffffffffull) != 0;
#else
    return __any_sync(0xffffffffu, predicate) != 0;
#endif
}

}  // namespace warp32
