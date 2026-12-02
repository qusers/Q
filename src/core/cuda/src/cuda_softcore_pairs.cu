#include <algorithm>
#include <cmath>
#include <vector>

#include "cuda_force_accumulation.cuh"
#include "cuda_softcore_pairs.cuh"
#include "qgpu_error.h"

namespace {

__device__ inline bool soft_mask_row(const SoftMaskView& view, int x_slot, int soft_cluster, int other_cluster, int y_cluster, size_t& row) {
    const int x_cluster = x_slot >> 5;
    long long tile;
    if (view.q_tile_map == nullptr) {
        // All pairs
        tile = static_cast<long long>(pair_tile_index(x_cluster, y_cluster, view.n_clusters));
    } else {
        // Run LRF
        tile = view.q_tile_map[static_cast<size_t>(soft_cluster - view.q_cluster_begin) * view.n_clusters + other_cluster];
        if (tile < 0) return false;
    }
    row = static_cast<size_t>(tile) * 32 + (x_slot & 31);
    return true;
}

__global__ void mark_soft_pairs_kernel(int n_total,
                                       const int* soft_slots,
                                       const int* atom_idx,
                                       const real_t* atom_softcore,  // >= 0 for a flagged slot, -1 otherwise
                                       real_t gate2,
                                       const real_t* cx, const real_t* cy, const real_t* cz,
                                       SoftMaskView view,
                                       int capacity,
                                       int* count,
                                       int* overflow,
                                       SoftPairEntry* entries) {
    const int s = soft_slots[blockIdx.y];
    const real_t sx = cx[s], sy = cy[s], sz = cz[s];
    const int s_cluster = s >> 5;

    for (int t = blockIdx.x * blockDim.x + threadIdx.x; t < n_total; t += gridDim.x * blockDim.x) {
        if (t == s || atom_idx[t] < 0) continue;

        if (t < s && atom_softcore[t] >= 0) continue;

        const real_t dx = cx[t] - sx;
        const real_t dy = cy[t] - sy;
        const real_t dz = cz[t] - sz;
        if (dx * dx + dy * dy + dz * dz >= gate2) continue;

        const int x_slot = min(s, t);
        const int y_slot = max(s, t);
        size_t row;
        if (!soft_mask_row(view, x_slot, s_cluster, t >> 5, y_slot >> 5, row)) continue;

        const uint32_t bit = uint32_t{1} << (y_slot & 31);
        if ((view.masks[row] & bit) == 0) continue;
        const int index = atomicAdd(count, 1);
        if (index >= capacity) {
            atomicExch(overflow, 1);
            continue;
        }
        entries[index] = {x_slot, y_slot, row, bit};
        atomicAnd(&view.masks[row], ~bit);
    }
}

// One thread per listed pair: the same physics as the tile kernel's soft pairs used to do,
// then the pair's bit is set again for the next step.
__global__ void soft_pairs_kernel(
    const int* count,
    int capacity,
    const SoftPairEntry* entries,
    SoftMaskView view,

    int n_states,
    const uint8_t* category,
    const int* q_state,
    const real_t* atom_lambdas,
    const real_t* atom_charge,
    const vdw_atom_param_t* atom_vdw,
    const real_t* atom_softcore,

    real_t coulomb_constant,
    int vdw_rule,
    GapsysKernelParams sc_params,
    foreign_targets_t foreign,
    RestScale rest,
    bool energy_step,

    const real_t* cx, const real_t* cy, const real_t* cz,
    const int* atom_idx,
    dvel_t* dvelocities,
    energy_accum_t* e) {
    const int n = min(*count, capacity);
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;

    const SoftPairEntry p = entries[i];
    const int x = p.x_slot;
    const int y = p.y_slot;

    const real_t dx = cx[y] - cx[x];
    const real_t dy = cy[y] - cy[x];
    const real_t dz = cz[y] - cz[x];
    const real_t dis2 = dx * dx + dy * dy + dz * dz;
    const real_t inv_dis2 = static_cast<real_t>(1.0) / dis2;
    real_t inv_dis = sqrt(inv_dis2);

    const vdw_atom_param_t vx = atom_vdw[x];
    const vdw_atom_param_t vy = atom_vdw[y];
    const real_t qij = atom_charge[x] * atom_charge[y];
    const real_t2 pair = combine_vdw(vdw_rule, vx.aii_normal, vx.bii_normal, vy.aii_normal, vy.bii_normal);

    real_t2 el = calc_electrostatic(qij, coulomb_constant, inv_dis);
    real_t2 vdw = calc_vdw(pair, inv_dis);

    const real_t sc = max(atom_softcore[x], atom_softcore[y]);  // >= 0: one of them is flagged
    const real_t sigma = softcore_pair_sigma(vdw_rule, vx.aii_normal, vx.bii_normal, vy.aii_normal, vy.bii_normal);
    const real_t dis = sqrt(dis2);
    const real_t2 el_hard = el, vdw_hard = vdw;
    if (sc > 0) apply_gapsys(sc_params, sc, sigma, qij, coulomb_constant, pair, dis, el, vdw);
    // At r = 0 a soft pair has a finite energy and no force direction.
    if (!(dis2 > 0)) inv_dis = 0;

    const uint8_t Q = static_cast<uint8_t>(AtomCategory::Q);
    const uint8_t cat_x = category[x];
    const uint8_t cat_y = category[y];
    const int n_q = static_cast<int>(cat_x == Q) + static_cast<int>(cat_y == Q);
    const int state = cat_x == Q ? q_state[x] : q_state[y];

    if (energy_step && dis2 > 0) {
        for (int k = 0; k < foreign.n; k++) {
            const real_t target_sc = static_cast<real_t>(foreign.sc[k][state]);
            real_t2 el_target = el_hard, vdw_target = vdw_hard;
            apply_gapsys(sc_params, target_sc, sigma, qij, coulomb_constant, pair, dis, el_target, vdw_target);
            const real_t diff = (el_target.x - el.x) + (vdw_target.x - vdw.x);
            if (diff != 0) {
                atomic_add_energy(&e[EnergyBuffer::foreign_index(n_states, k)], static_cast<real_t>(foreign.shape_weight(k, state, n_q)) * diff);
            }
        }
    }

    const real_t lambda = min(atom_lambdas[x], atom_lambdas[y]) * static_cast<real_t>(rest.pair(n_q));
    const real_t dva = (el.y + vdw.y) * inv_dis * lambda;

    const int atom_x = atom_idx[x];
    const int atom_y = atom_idx[y];
    atomic_add_force(&dvelocities[atom_x].x, -dva * dx);
    atomic_add_force(&dvelocities[atom_x].y, -dva * dy);
    atomic_add_force(&dvelocities[atom_x].z, -dva * dz);
    atomic_add_force(&dvelocities[atom_y].x, dva * dx);
    atomic_add_force(&dvelocities[atom_y].y, dva * dy);
    atomic_add_force(&dvelocities[atom_y].z, dva * dz);

    if (energy_step) {
        const int coul_slot = nb_coul_slot(cat_x, cat_y, q_state[x], q_state[y], n_states);
        atomic_add_energy(&e[coul_slot], el.x);
        atomic_add_energy(&e[coul_slot + 1], vdw.x);
    }

    // Give the pair back to the tile kernel's masks.
    atomicOr(&view.masks[p.row], p.bit);
}

}  // namespace

void CudaSoftcorePairs::init(Context& ctx, const NonbondedData& data) {
    data_ = &data;
    n_soft_slots_ = 0;
    if (data.softcore.method == SC_NONE) return;

    const int n_total = data.n_total;
    const int* atom_idx = data.atom_idx->cpu_data_p;
    const uint8_t* category = data.category->cpu_data_p;
    const real_t* charge = data.atom_charge->cpu_data_p;
    const vdw_atom_param_t* vdw = data.atom_vdw->cpu_data_p;

    std::vector<int> soft_slots;
    for (int i = 0; i < n_total; i++) {
        if (data.softcore_enabled[i]) soft_slots.push_back(i);
    }
    if (soft_slots.empty()) return;

    // Q slots are one contiguous block of clusters: [P][Q state 0][Q state 1]...[W].
    int first_q = -1, last_q = -1;
    for (int i = 0; i < n_total; i++) {
        if (category[i] != static_cast<uint8_t>(AtomCategory::Q)) continue;
        if (first_q < 0) first_q = i;
        last_q = i;
    }
    // q atoms are in the cluster [q_cluster_begin_, q_cluster_end_)
    q_cluster_begin_ = first_q >> 5;
    q_cluster_end_ = (last_q >> 5) + 1;

    // Gate: the largest soft-core radius of any pair of a flagged slot, at sc = 1.
    const GapsysKernelParams& p = data.softcore;
    double gate = 0;
    for (int s : soft_slots) {
        for (int t = 0; t < n_total; t++) {
            if (t == s || atom_idx[t] < 0) continue;

            const double sigma = softcore_pair_sigma(ctx.topo.vdw_rule, vdw[s].aii_normal, vdw[s].bii_normal, vdw[t].aii_normal, vdw[t].bii_normal);
            gate = std::max(gate, static_cast<double>(p.lj_scale) * sigma);

            const double qq = std::fabs(static_cast<double>(charge[s]) * static_cast<double>(charge[t]));
            if (qq != 0) gate = std::max(gate, static_cast<double>(p.alpha_q) * (1.0 + static_cast<double>(p.sigma_q) * qq));
        }
    }

    gate = gate * 1.001 + 1e-3;  // margin for rounding in real_t
    gate2_ = static_cast<real_t>(gate * gate);

    n_soft_slots_ = static_cast<int>(soft_slots.size());
    capacity_ = n_soft_slots_ * kMaxPairsPerSoftSlot;

    soft_slots_ = HostDeviceBuffer<int>::from_vector(soft_slots, true);
    entries_ = std::make_unique<HostDeviceBuffer<SoftPairEntry>>(static_cast<size_t>(capacity_), false, true);

    count_ = std::make_unique<HostDeviceBuffer<int>>(1, true, true);
    overflow_ = std::make_unique<HostDeviceBuffer<int>>(1, true, true);
}

void CudaSoftcorePairs::mark(Context& ctx, const NonbondedCoordinates& coords, const SoftMaskView& view) {
    if (!enabled()) return;
    check_cuda(cudaMemsetAsync(count_->gpu_data_p, 0, sizeof(int)));

    constexpr int threads = 256;
    const int blocks_x = std::min((data_->n_total + threads - 1) / threads, 32);
    const dim3 grid(blocks_x, n_soft_slots_);

    mark_soft_pairs_kernel<<<grid, threads>>>(
        data_->n_total,
        soft_slots_->gpu_data_p,
        data_->atom_idx->gpu_data_p,
        data_->atom_softcore->gpu_data_p,
        gate2_,
        coords.x, coords.y, coords.z,
        view,
        capacity_,
        count_->gpu_data_p,
        overflow_->gpu_data_p,
        entries_->gpu_data_p);
    check_cuda(cudaGetLastError());
}

void CudaSoftcorePairs::calc(Context& ctx, const NonbondedCoordinates& coords, const SoftMaskView& view) {
    if (!enabled()) return;
    constexpr int threads = 128;

    const int blocks = (capacity_ + threads - 1) / threads;

    soft_pairs_kernel<<<blocks, threads>>>(
        count_->gpu_data_p,
        capacity_,
        entries_->gpu_data_p,
        view,

        ctx.n_lambdas(),
        data_->category->gpu_data_p,
        data_->q_state->gpu_data_p,
        data_->atom_lambdas->gpu_data_p,
        data_->atom_charge->gpu_data_p,
        data_->atom_vdw->gpu_data_p,
        data_->atom_softcore->gpu_data_p,

        static_cast<real_t>(ctx.topo.coulomb_constant),
        ctx.topo.vdw_rule,
        data_->softcore,
        ctx.foreign_targets,
        ctx.rest_scale,
        ctx.energy_step,

        coords.x, coords.y, coords.z,
        data_->atom_idx->gpu_data_p,
        ctx.dvelocities->gpu_data_p,
        ctx.energy.device());
    check_cuda(cudaGetLastError());

    // The energies are downloaded on these steps anyway, so the extra sync costs nothing.
    if (ctx.energy_step) check_overflow();
}

void CudaSoftcorePairs::check_overflow() {
    overflow_->download();
    if (overflow_->cpu_data_p[0] != 0) {
        throw QgpuError("Soft-core pair list overflow: raise CudaSoftcorePairs::kMaxPairsPerSoftSlot");
    }
}
