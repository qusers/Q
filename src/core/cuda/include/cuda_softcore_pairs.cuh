#pragma once
#include <memory>

#include "cuda_lrf_force.cuh"
#include "nonbonded_force.h"

// The pair masks the force kernel of this step reads, and how a pair of slots maps to a row of them.
//   direct path: masks = NonbondedData::pair_masks, tile = pair_tile_index(cx, cy), q_tile_map = nullptr
//   LRF path:    masks = the exact-tile masks, tile = q_tile_map[(Q cluster - q_cluster_begin) * n_clusters + other cluster]
struct SoftMaskView {
    uint32_t* masks = nullptr;
    const int* q_tile_map = nullptr;
    int n_clusters = 0;
    int q_cluster_begin = 0;
};

// One pair of a soft-core slot that is close enough for Gapsys to matter.
// x_slot < y_slot; row/bit is the bit of the pair in SoftMaskView::masks.
struct SoftPairEntry {
    int x_slot;
    int y_slot;
    size_t row;
    uint32_t bit;
};

// Gapsys soft-core pairs, kept out of the tile kernels.
//
// Gapsys changes a pair only for r < rsc <= gate. Each step:
//   mark(): list every pair of a flagged Q slot with r < gate and clear its bit in the masks,
//           so the tile kernel skips it;
//   (tile kernel: hard pairs only)
//   calc(): compute the listed pairs (hard or soft, foreign work) and set their bits again.
class CudaSoftcorePairs final {
   public:
    void init(Context& ctx, const NonbondedData& data);
    bool enabled() const { return n_soft_slots_ > 0; }

    int q_cluster_begin() const { return q_cluster_begin_; }
    int q_cluster_end() const { return q_cluster_end_; }

    void mark(Context& ctx, const NonbondedCoordinates& coords, const SoftMaskView& view);
    void calc(Context& ctx, const NonbondedCoordinates& coords, const SoftMaskView& view);

   private:
    void check_overflow();

    // Neighbours within the gate (a few Angstrom) per flagged slot; overflow aborts the run.
    static constexpr int kMaxPairsPerSoftSlot = 512;

    const NonbondedData* data_ = nullptr;

    int n_soft_slots_ = 0;
    int capacity_ = 0;
    real_t gate2_ = 0;
    int q_cluster_begin_ = 0;
    int q_cluster_end_ = 0;

    std::unique_ptr<HostDeviceBuffer<int>> soft_slots_;
    std::unique_ptr<HostDeviceBuffer<SoftPairEntry>> entries_;
    std::unique_ptr<HostDeviceBuffer<int>> count_;
    std::unique_ptr<HostDeviceBuffer<int>> overflow_;
};