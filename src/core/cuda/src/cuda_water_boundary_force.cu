#include "constants.h"
#include "cuda_force_accumulation.cuh"
#include "cuda_water_boundary_force.cuh"
#include "geometry.h"

namespace {
constexpr int kBlockSize = 256;  // power of two: the polarisation kernel reduces over a block

/*
 * Each thread processes one water molecule.
 *
 * Only the oxygen atom receives the radial force.
 */
__global__ void calc_radix_kernel(
    int n_waters,
    int n_atoms_solute,
    const coord_t* coords,
    const bool* excluded,
    const double* temperature_results,
    topo_t topo,
    md_t md,
    double Dwmz,
    double awmz,
    dvel_t* dvelocities,
    energy_accum_t* energy,
    bool energy_step) {
    const int water_idx = blockIdx.x * blockDim.x + threadIdx.x;

    if (water_idx >= n_waters) return;

    const int oxygen_idx = n_atoms_solute + 3 * water_idx;

    if (excluded[oxygen_idx]) return;

    const double shift = md.radial_force != 0.0 ? sqrt(Boltz * temperature_results[R_TFREE] / md.radial_force) : 0.0;

    const double dx = coords[oxygen_idx].x - topo.solvent_center.x;

    const double dy = coords[oxygen_idx].y - topo.solvent_center.y;

    const double dz = coords[oxygen_idx].z - topo.solvent_center.z;

    const double b = sqrt(dx * dx + dy * dy + dz * dz);

    const double db = b - (topo.solvent_radius - shift);

    double ener;
    double dv;

    if (db > 0.0) {
        ener = 0.5 * md.radial_force * db * db - Dwmz;
        dv = md.radial_force * db / b;
    } else if (b > 0.0) {
        const double fexp = exp(awmz * db);
        ener = Dwmz * (fexp * fexp - 2.0 * fexp);
        dv = -2.0 * Dwmz * awmz * (fexp - fexp * fexp) / b;
    } else {
        ener = 0.0;
        dv = 0.0;
    }

    if (energy_step) atomic_add_energy(&energy[E_RESTR_RADX], ener);

    atomic_add_force(&dvelocities[oxygen_idx].x, dv * dx);

    atomic_add_force(&dvelocities[oxygen_idx].y, dv * dy);

    atomic_add_force(&dvelocities[oxygen_idx].z, dv * dz);
}

__global__ void prepare_wshells_kernel(int n_shells, int itdis_update_steps, bool update_theta_corr, shell_t* wshells) {
    const int shell_idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (shell_idx >= n_shells) return;

    shell_t& shell = wshells[shell_idx];

    if (update_theta_corr) {
        shell.avtheta /= static_cast<double>(itdis_update_steps);
        shell.avn_inshell /= static_cast<double>(itdis_update_steps);
        shell.theta_corr += shell.avtheta - acos(shell.cstb);

        shell.avtheta = 0;
        shell.avn_inshell = 0;
    }

    shell.n_inshell = 0;
}

__global__ void calc_theta_and_shell_kernel(int n_waters,
                                            int n_atoms_solute,
                                            int n_shells,
                                            int n_max_inshell,
                                            const coord_t* coords,
                                            const bool* excluded,
                                            topo_t topo,
                                            shell_t* wshells,
                                            double* theta,
                                            int* list_sh,
                                            double* shell_theta) {
    const int water_idx = blockIdx.x * blockDim.x + threadIdx.x;

    if (water_idx >= n_waters) return;

    const int wi = n_atoms_solute + 3 * water_idx;

    if (excluded[wi]) return;

    coord_t rmu = coords[wi + 1] + coords[wi + 2] - coords[wi] * 2.0;

    const double rm = norm(rmu);
    rmu = rmu / rm;

    coord_t rcu = coords[wi] - topo.solvent_center;

    const double rc = norm(rcu);
    rcu = rcu / rc;

    double cos_th = dot(rmu, rcu);

    if (cos_th > 1.0) {
        cos_th = 1.0;
    } else if (cos_th < -1.0) {
        cos_th = -1.0;
    }

    const double water_theta = acos(cos_th);
    theta[water_idx] = water_theta;

    const shell_t& inner_shell = wshells[n_shells - 1];

    const double inner_boundary = inner_shell.router - inner_shell.dr;

    if (rc <= inner_boundary) {
        return;
    }

    int shell_idx = n_shells - 1;

    while (shell_idx > 0 && rc > wshells[shell_idx].router) {
        --shell_idx;
    }

    const int position = atomicAdd(&wshells[shell_idx].n_inshell, 1);
    list_sh[shell_idx * n_max_inshell + position] = water_idx;
    shell_theta[shell_idx * n_max_inshell + position] = water_theta;
}

// One block works on one shell: block b of a shell holds its positions [b * blockDim.x, (b + 1) * blockDim.x).
// blockDim.x must be kBlockSize.
__global__ void calc_polx_force_with_rank_kernel(int n_atoms_solute,
                                                 int n_max_inshell,
                                                 int blocks_per_shell,
                                                 const coord_t* coords,
                                                 const int* list_sh,
                                                 const double* shell_theta,
                                                 shell_t* wshells,
                                                 topo_t topo,
                                                 md_t md,
                                                 dvel_t* dvelocities,
                                                 energy_accum_t* energy,
                                                 bool energy_step) {
    __shared__ double tile_theta[kBlockSize];
    __shared__ int tile_water[kBlockSize];

    const int lane = threadIdx.x;
    const int shell_idx = blockIdx.x / blocks_per_shell;
    const int block_start = (blockIdx.x % blocks_per_shell) * kBlockSize;
    const int position = block_start + lane;

    const int shell_size = wshells[shell_idx].n_inshell;

    // Uniform for the whole block.
    if (block_start >= shell_size) return;

    const int shell_offset = shell_idx * n_max_inshell;

    // Threads past the end of the shell compute nothing, but still take part in the block-wide steps.
    const int water_idx = position < shell_size ? list_sh[shell_offset + position] : -1;
    const bool active = water_idx >= 0;

    // shell_theta holds the thetas of a shell in list_sh order.
    const double current_theta = active ? shell_theta[shell_offset + position] : 0.0;

    // Rank of this water among the thetas of its shell; the water index breaks ties. The shell is
    // read one tile at a time through shared memory, so each thread does two global reads per tile
    // instead of one per water.
    int rank = 0;
    for (int tile_start = 0; tile_start < shell_size; tile_start += kBlockSize) {
        const int source = tile_start + lane;
        if (source < shell_size) {
            tile_theta[lane] = shell_theta[shell_offset + source];
            tile_water[lane] = list_sh[shell_offset + source];
        }
        __syncthreads();

        const int tile_size = min(kBlockSize, shell_size - tile_start);
        for (int other = 0; other < tile_size; ++other) {
            const double other_theta = tile_theta[other];

            if (other_theta < current_theta || (other_theta == current_theta && tile_water[other] < water_idx)) {
                ++rank;
            }
        }
        __syncthreads();
    }

    if (active) {
        double cos_arg = 1.0 + (1.0 - 2.0 * (rank + 1)) / static_cast<double>(shell_size);

        if (cos_arg > 1.0) {
            cos_arg = 1.0;
        } else if (cos_arg < -1.0) {
            cos_arg = -1.0;
        }

        double target_theta = acos(cos_arg);

        target_theta -= 1.5 * sin(target_theta) * wshells[shell_idx].cstb;

        if (target_theta < 0.0) {
            target_theta = 0.0;
        } else if (target_theta > M_PI) {
            target_theta = M_PI;
        }

        const double dtheta = current_theta - target_theta + wshells[shell_idx].theta_corr;

        const double ener = 0.5 * md.polarisation_force * dtheta * dtheta;

        if (energy_step) atomic_add_energy(&energy[E_RESTR_POLX], ener);

        const double dv = md.polarisation_force * dtheta;

        const int wi = n_atoms_solute + 3 * water_idx;

        coord_t rmu = coords[wi + 1] + coords[wi + 2] - coords[wi] * 2.0;

        const double rm = norm(rmu);
        rmu = rmu / rm;

        coord_t rcu = coords[wi] - topo.solvent_center;

        const double rc = norm(rcu);
        rcu = rcu / rc;

        double cos_th = dot(rmu, rcu);

        if (cos_th > 1.0) {
            cos_th = 1.0;
        } else if (cos_th < -1.0) {
            cos_th = -1.0;
        }

        double sin_th = sin(acos(cos_th));

        if (fabs(sin_th) < k_singular_sin_epsilon) {
            sin_th = k_singular_sin_epsilon;
        }

        const double f0 = -dv / sin_th;

        const coord_t g_mu = (rcu - rmu * cos_th) / rm;

        const coord_t g_c = (rmu - rcu * cos_th) / rc;

        const coord_t fO = g_mu * (-2.0) + g_c;

        const coord_t fH = g_mu;

        atomic_add_force(&dvelocities[wi].x, f0 * fO.x);

        atomic_add_force(&dvelocities[wi].y, f0 * fO.y);

        atomic_add_force(&dvelocities[wi].z, f0 * fO.z);

        atomic_add_force(&dvelocities[wi + 1].x, f0 * fH.x);

        atomic_add_force(&dvelocities[wi + 1].y, f0 * fH.y);

        atomic_add_force(&dvelocities[wi + 1].z, f0 * fH.z);

        atomic_add_force(&dvelocities[wi + 2].x, f0 * fH.x);

        atomic_add_force(&dvelocities[wi + 2].y, f0 * fH.y);

        atomic_add_force(&dvelocities[wi + 2].z, f0 * fH.z);

    }

    // avtheta += sum(theta) / shell_size. Summed over the block first: one atomic add per block
    // instead of one per water on the same address.
    tile_theta[lane] = active ? current_theta / static_cast<double>(shell_size) : 0.0;
    __syncthreads();
    for (int stride = kBlockSize / 2; stride > 0; stride >>= 1) {
        if (lane < stride) tile_theta[lane] += tile_theta[lane + stride];
        __syncthreads();
    }

    if (lane == 0) {
        atomicAdd(&wshells[shell_idx].avtheta, tile_theta[0]);

        // One thread per non-empty shell updates avn_inshell.
        if (block_start == 0) {
            atomicAdd(&wshells[shell_idx].avn_inshell, static_cast<double>(shell_size));
        }
    }
}

}  // namespace

void CudaWaterBoundaryForce::calc(Context& ctx, int iteration) {
    if (ctx.n_waters() <= 0) return;
    calc_radix(ctx);

    if (ctx.md.polarisation) {
        calc_polx(ctx, iteration);
    }
}

void CudaWaterBoundaryForce::calc_radix(
    Context& ctx) {
    const int num_blocks =
        (ctx.n_waters() + kBlockSize - 1) /
        kBlockSize;

    calc_radix_kernel<<<num_blocks, kBlockSize>>>(
        ctx.n_waters(),
        ctx.n_atoms_solute,
        ctx.coords->gpu_data_p,
        ctx.excluded->gpu_data_p,
        temperature_->data().results->gpu_data_p,
        ctx.topo,
        ctx.md,
        data_.Dwmz,
        data_.awmz,
        ctx.dvelocities->gpu_data_p,
        ctx.energy.device(),
        ctx.energy_step);
}

void CudaWaterBoundaryForce::calc_polx(Context& ctx, int iteration) {
    const int n_shells = data_.n_shells;
    const int n_max_inshell = data_.n_max_inshell;

    if (n_shells <= 0 || n_max_inshell <= 0 || ctx.n_waters() <= 0) return;

    shell_t* device_wshells = data_.wshells->gpu_data_p;
    double* device_theta = data_.theta->gpu_data_p;
    int* device_list_sh = data_.list_sh->gpu_data_p;

    const int total_slots = n_shells * n_max_inshell;
    if (!shell_theta_ || shell_theta_->length != static_cast<size_t>(total_slots)) {
        shell_theta_ = std::make_unique<HostDeviceBuffer<double>>(total_slots, false, true);
    }
    double* device_shell_theta = shell_theta_->gpu_data_p;

    const int itdis_update_steps = ctx.md.hmr ? itdis_update / 2.0 : itdis_update;
    const bool update_theta_corr = iteration != 0 && iteration % itdis_update_steps == 0;
    const int shell_blocks = (n_shells + kBlockSize - 1) / kBlockSize;

    prepare_wshells_kernel<<<shell_blocks, kBlockSize>>>(n_shells, itdis_update_steps, update_theta_corr, device_wshells);

    const int water_blocks = (ctx.n_waters() + kBlockSize - 1) / kBlockSize;
    calc_theta_and_shell_kernel<<<water_blocks, kBlockSize>>>(ctx.n_waters(),
                                                              ctx.n_atoms_solute,
                                                              n_shells,
                                                              n_max_inshell,
                                                              ctx.coords->gpu_data_p,
                                                              ctx.excluded->gpu_data_p,
                                                              ctx.topo,
                                                              device_wshells,
                                                              device_theta,
                                                              device_list_sh,
                                                              device_shell_theta);
    check_cuda(cudaGetLastError());

    const int blocks_per_shell = (n_max_inshell + kBlockSize - 1) / kBlockSize;
    calc_polx_force_with_rank_kernel<<<n_shells * blocks_per_shell, kBlockSize>>>(
        ctx.n_atoms_solute,
        n_max_inshell,
        blocks_per_shell,
        ctx.coords->gpu_data_p,
        device_list_sh,
        device_shell_theta,
        device_wshells,
        ctx.topo,
        ctx.md,
        ctx.dvelocities->gpu_data_p,
        ctx.energy.device(),
        ctx.energy_step);
}

void CudaWaterBoundaryForce::sync_for_output(
    Context& ctx) {
    if (data_.wshells &&
        ctx.md.polarisation) {
        data_.wshells->download();
    }

    WaterBoundaryForce::sync_for_output(ctx);
}
