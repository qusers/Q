#include "constants.h"
#include "cuda_bonded_force.cuh"
#include "cuda_force_accumulation.cuh"
#include "geometry.h"

namespace {
__device__ double morse_coupling(const morse_coupling_t& coupling, const coord_t* coords, dvel_t* dvelocities, const double v, const double weight) {
    if (coupling.i < 0) {
        return 1.0;
    }

    const int bi = coupling.i;
    const int bj = coupling.j;
    const coord_t d = coords[bj] - coords[bi];
    const double r = norm(d);
    auto scale = calc_morse_coupling(coupling.a, r, coupling.r0);
    if (coupling.inverted) {
        scale.x = 1.0 - scale.x;
        scale.y = -scale.y;
    }

    double gamma = scale.x;

    // U0 * grad(gamma), accumulated on the coupled bond endpoints.
    if (scale.y != 0.0) {
        const double ampl = v * scale.y / r * weight;

        atomic_add_force(&dvelocities[bi].x, -ampl * d.x);
        atomic_add_force(&dvelocities[bi].y, -ampl * d.y);
        atomic_add_force(&dvelocities[bi].z, -ampl * d.z);

        atomic_add_force(&dvelocities[bj].x, ampl * d.x);
        atomic_add_force(&dvelocities[bj].y, ampl * d.y);
        atomic_add_force(&dvelocities[bj].z, ampl * d.z);
    }
    return gamma;
}

__device__ void compute_special_pair(int i, const special_pair_term_t* terms, const foreign_targets_t& foreign, bool energy_step, const RestScale& rest, int n_states, const double* lambdas, const coord_t* coords,
                                     dvel_t* dvel, energy_accum_t* energy) {
    const auto& term = terms[i];
    // The difference of the double coordinates, then working precision (as compute_torsion).
    const real_t3 d = real3_cast<real_t>(coords[term.aj] - coords[term.ai]);
    const real_t r = norm(d);

    const double weight = term.state < 0 ? 1.0 : lambdas[term.state];
    const bool soft = term.sc_lj > 0 || term.sc_q > 0;
    const real_t sc = soft ? static_cast<real_t>(pow(fmax(0.0, 1.0 - weight), 1.0 / 6.0)) : static_cast<real_t>(0);
    const auto result = calc_special_pair(term, r, sc);

    if (energy_step && soft) {
        for (int k = 0; k < foreign.n; k++) {
            const auto target = calc_special_pair(term, r, static_cast<real_t>(foreign.sc[k][term.state]));
            const real_t diff = (target.coul + target.vdw) - (result.coul + result.vdw);
            if (diff != 0) {
                atomic_add_energy(&energy[EnergyBuffer::foreign_index(n_states, k)], foreign.shape_weight(k, term.state, term.n_q) * static_cast<double>(diff));
            }
        }
    }

    const real_t ampl = result.dv / r * static_cast<real_t>(weight * rest.pair(term.n_q));

    atomic_add_force(&dvel[term.ai].x, -ampl * d.x);
    atomic_add_force(&dvel[term.ai].y, -ampl * d.y);
    atomic_add_force(&dvel[term.ai].z, -ampl * d.z);

    atomic_add_force(&dvel[term.aj].x, ampl * d.x);
    atomic_add_force(&dvel[term.aj].y, ampl * d.y);
    atomic_add_force(&dvel[term.aj].z, ampl * d.z);

    if (energy_step) {
        atomic_add_energy(&energy[term.coul_slot], result.coul);
        atomic_add_energy(&energy[term.vdw_slot], result.vdw);
    }
}

__device__ void compute_bond(int i, const bond_idx_t* ids, const cbond_t* params, const int* eslot, const int* states, const foreign_targets_t& foreign, int n_states, const double* lambdas, const coord_t* coords, dvel_t* dvel, energy_accum_t* e_bond, bool energy_step) {
    const int ai = ids[i].i, aj = ids[i].j;
    const int s = states[i];
    const double switch_ln = params[i].switch_ln;
    const double weight = s < 0 ? 1.0 : bond_switch_weight(switch_ln, lambdas[s]);

    coord_t d = coords[aj] - coords[ai];
    const double r = norm(d);
    auto [v, dv] = calc_bond(params[i], r);
    const double ampl = dv / r * weight;

    if (energy_step) {
        if (switch_ln != 0.0) {
            atomic_add_energy(&e_bond[eslot[i]], weight * v);
            for (int k = 0; k < foreign.n; k++) {
                const double diff = bond_switch_weight(switch_ln, foreign.weight[k][s]) - weight;
                if (diff != 0) atomic_add_energy(&e_bond[EnergyBuffer::foreign_index(n_states, k)], diff * v);
            }
        } else {
            atomic_add_energy(&e_bond[eslot[i]], v);
        }
    }
    atomic_add_force(&dvel[ai].x, -ampl * d.x);
    atomic_add_force(&dvel[ai].y, -ampl * d.y);
    atomic_add_force(&dvel[ai].z, -ampl * d.z);
    atomic_add_force(&dvel[aj].x, ampl * d.x);
    atomic_add_force(&dvel[aj].y, ampl * d.y);
    atomic_add_force(&dvel[aj].z, ampl * d.z);
}

__device__ void compute_angle(int i, const angle_idx_t* ids, const dparam2_t* params, const int* eslot, const int* states, const morse_coupling_t* couplings, const double* lambdas, const coord_t* coords, dvel_t* dvel, energy_accum_t* e_angle, bool energy_step) {
    const int ai = ids[i].i, aj = ids[i].j, ak = ids[i].k;
    const double k = params[i].x;
    const double th_eq = params[i].y;
    const int s = states[i];
    const double weight = s < 0 ? 1.0 : lambdas[s];

    coord_t aji = coords[ai] - coords[aj];
    coord_t ajk = coords[ak] - coords[aj];

    double r_ji = norm(aji);
    double r_jk = norm(ajk);

    double cos_th = dot(aji, ajk) / (r_ji * r_jk);
    cos_th = min(cos_th, pt999);
    cos_th = max(cos_th, -pt999);

    const double th = acos(cos_th);
    auto [v, dv_per_angle] = calc_angle(k, th, th_eq);

    double gamma = morse_coupling(couplings[i], coords, dvel, v, weight);

    dv_per_angle *= gamma;
    if (energy_step) {
        atomic_add_energy(&e_angle[eslot[i]], v * gamma);
    }

    coord_t perpendicular_v = get_perpendicular_vector(aji, ajk);
    double sin_th = sin(th);
    double f1 = sin_th;
    f1 = -1.0 / f1;
    perpendicular_v = perpendicular_v * f1 / r_ji;
    coord_t force1 = perpendicular_v * dv_per_angle * weight;
    atomic_add_force(&dvel[ai].x, force1.x);
    atomic_add_force(&dvel[ai].y, force1.y);
    atomic_add_force(&dvel[ai].z, force1.z);

    coord_t perpendicular_v2 = get_perpendicular_vector(ajk, aji);
    perpendicular_v2 = perpendicular_v2 * f1 / r_jk;
    coord_t force2 = perpendicular_v2 * dv_per_angle * weight;
    atomic_add_force(&dvel[ak].x, force2.x);
    atomic_add_force(&dvel[ak].y, force2.y);
    atomic_add_force(&dvel[ak].z, force2.z);

    atomic_add_force(&dvel[aj].x, -(force1.x + force2.x));
    atomic_add_force(&dvel[aj].y, -(force1.y + force2.y));
    atomic_add_force(&dvel[aj].z, -(force1.z + force2.z));
}

__device__ void compute_torsion(int i, const dihe_idx_t* ids, const torsion_param_t* params, const int* eslot, const int* states, const morse_coupling_t* couplings, const double* lambdas, const coord_t* coords, dvel_t* dvelocities, energy_accum_t* e_torsion, double rest, bool energy_step) {
    const int ai = ids[i].i, aj = ids[i].j, ak = ids[i].k, al = ids[i].l;
    const int s = states[i];
    const double weight = s >= 0 ? lambdas[s] * rest : (s == REST_TORSION ? rest : 1.0);

    real_t3 aji = real3_cast<real_t>(coords[ai] - coords[aj]);
    real_t3 ajk = real3_cast<real_t>(coords[ak] - coords[aj]);
    real_t3 akl = real3_cast<real_t>(coords[al] - coords[ak]);

    real_t3 n_ijk = cross(aji, ajk);  // The order is important
    real_t3 n_jkl = cross(akl, ajk);

    real_t norm_ijk = norm(n_ijk);
    real_t norm_jkl = norm(n_jkl);
    real_t cos_phi = dot(n_ijk, n_jkl) / (norm_ijk * norm_jkl);
    cos_phi = min(cos_phi, static_cast<real_t>(1.0));
    cos_phi = max(cos_phi, static_cast<real_t>(-1.0));
    real_t phi = acos(cos_phi);

    //
    if (dot(ajk, cross(n_ijk, n_jkl)) < 0) {
        phi = -phi;
    }

    const real_t k = params[i].k, gamma = params[i].d, paths = params[i].paths;
    const real_t n = params[i].n;

    auto [v, dv_per_angle] = calc_torsion(k, n, phi, gamma, paths);
    double morse_scale = morse_coupling(couplings[i], coords, dvelocities, v, weight);

    if (energy_step) {
        atomic_add_energy(&e_torsion[eslot[i]], static_cast<double>(v) * morse_scale);
    }

    real_t3 di = get_perpendicular_vector(n_ijk, n_jkl);

    real_t sin_phi = sin(phi);

    real_t force_per_cos;
    if (abs(sin_phi) < tm06) {
        /*
        dv_per_angle = dU / dphi = -k * n * sin(n * phi - gamma) * paths
        force_per_cos = -dv_per_angle / sin_phi =  k * n * paths * sin(n * phi - gamma) / sin(phi)
        when phi = 0 or pi. sin(phi) = 0
        l'Hopital:
        f(phi) -> 0, g(phi) -> 0
        lim f(phi) / g(phi) = lim f'(phi) / g'(phi)

        lim sin(n * phi - gamma) / sin(phi)
        f(phi) = sin(n * phi - gamma)
        g(phi) = sin(phi)
        f'(phi) = n * cos(n * phi - gamma)
        g'(phi) = cos(phi)
        */

        real_t cos_phi_limit = cos_phi < 0 ? -1 : 1;
        force_per_cos = k * n * n * paths * cos(n * phi - gamma) / cos_phi_limit;
    } else {
        force_per_cos = -dv_per_angle / sin_phi;
    }
    force_per_cos *= static_cast<real_t>(weight) * morse_scale;

    di = di / norm_ijk;

    real_t3 dl = get_perpendicular_vector(n_jkl, n_ijk);
    dl = dl / norm_jkl;

    real_t3 dpi = cross(ajk, di);
    real_t3 dpl = cross(ajk, dl);
    real_t3 dpj = cross((aji - ajk), di) + cross(akl, dl);
    real_t3 dpk = cross(static_cast<real_t>(-1) * (ajk + akl), dl) - cross(aji, di);

    atomic_add_force(&dvelocities[ai].x, force_per_cos * dpi.x);
    atomic_add_force(&dvelocities[ai].y, force_per_cos * dpi.y);
    atomic_add_force(&dvelocities[ai].z, force_per_cos * dpi.z);

    atomic_add_force(&dvelocities[al].x, force_per_cos * dpl.x);
    atomic_add_force(&dvelocities[al].y, force_per_cos * dpl.y);
    atomic_add_force(&dvelocities[al].z, force_per_cos * dpl.z);

    atomic_add_force(&dvelocities[aj].x, force_per_cos * dpj.x);
    atomic_add_force(&dvelocities[aj].y, force_per_cos * dpj.y);
    atomic_add_force(&dvelocities[aj].z, force_per_cos * dpj.z);

    atomic_add_force(&dvelocities[ak].x, force_per_cos * dpk.x);
    atomic_add_force(&dvelocities[ak].y, force_per_cos * dpk.y);
    atomic_add_force(&dvelocities[ak].z, force_per_cos * dpk.z);
}

__device__ void compute_improper(int i, const dihe_idx_t* ids, const dparam2_t* params, const int* eslot, const int* states, const morse_coupling_t* couplings, bool topology_periodic, const double* lambdas, const coord_t* coords, dvel_t* dvelocities, energy_accum_t* e_improper, bool energy_step) {
    const int ai = ids[i].i, aj = ids[i].j, ak = ids[i].k, al = ids[i].l;
    const int s = states[i];
    const bool is_q = s >= 0;
    const double weight = is_q ? lambdas[s] : 1.0;

    // The differences of the double coordinates, then working precision (as compute_torsion).
    const real_t3 aji = real3_cast<real_t>(coords[ai] - coords[aj]);
    const real_t3 ajk = real3_cast<real_t>(coords[ak] - coords[aj]);
    const real_t3 akl = real3_cast<real_t>(coords[al] - coords[ak]);

    const real_t3 n_ijk = cross(aji, ajk);
    const real_t3 n_jkl = cross(akl, ajk);

    const real_t norm_ijk = norm(n_ijk);
    const real_t norm_jkl = norm(n_jkl);
    real_t cos_phi = dot(n_ijk, n_jkl) / (norm_ijk * norm_jkl);
    const real_t limit = is_q ? static_cast<real_t>(pt999) : static_cast<real_t>(1);
    cos_phi = min(cos_phi, limit);
    cos_phi = max(cos_phi, -limit);
    real_t phi = acos(cos_phi);

    if (dot(ajk, cross(n_ijk, n_jkl)) < 0) {
        phi = -phi;
    }

    const real_t k = static_cast<real_t>(params[i].x), phi0 = static_cast<real_t>(params[i].y);

    const bool periodic = !is_q && topology_periodic;

    const auto potential = periodic ? calc_improper2(k, phi0, phi) : calc_q_improper(k, phi0, phi);
    const real_t v = potential.x;
    const real_t dv_per_angle = potential.y;

    const double morse_scale = morse_coupling(couplings[i], coords, dvelocities, v, weight);

    if (energy_step) {
        atomic_add_energy(&e_improper[eslot[i]], static_cast<double>(v) * morse_scale);
    }

    real_t3 di = get_perpendicular_vector(n_ijk, n_jkl);
    const real_t sin_phi = sin(phi);
    real_t force_per_cos;
    if (abs(sin_phi) < static_cast<real_t>(tm06)) {
        const real_t cos_phi_limit = cos_phi < 0 ? -1 : 1;
        if (periodic) {
            /*
            dv_per_angle = k * -2.0 * sin(2.0 * phi - phi0)
            force_per_cos = -dv_per_angle / sin_phi = 2.0 * k * sin(2.0 * phi - phi0) / sin(phi)

            f(phi) = 2.0 * k * sin(2.0 * phi - phi0)
            f' = 2.0 * k * cos(2.0 * phi - phi0) * 2.0

            g(phi) = sin(phi)
            g' = cos(phi)
            */
            force_per_cos = static_cast<real_t>(4) * k * cos(static_cast<real_t>(2) * phi - phi0) / cos_phi_limit;
        } else {
            // limit of -k*(phi - phi0) / sin(phi)
            force_per_cos = -k / cos_phi_limit;
        }
    } else {
        force_per_cos = -dv_per_angle / sin_phi;
    }
    force_per_cos *= static_cast<real_t>(weight * morse_scale);
    di = di / norm_ijk;

    real_t3 dl = get_perpendicular_vector(n_jkl, n_ijk);
    dl = dl / norm_jkl;

    const real_t3 dpi = cross(ajk, di);
    const real_t3 dpl = cross(ajk, dl);
    const real_t3 dpj = cross((aji - ajk), di) + cross(akl, dl);
    const real_t3 dpk = cross(static_cast<real_t>(-1) * (ajk + akl), dl) - cross(aji, di);

    atomic_add_force(&dvelocities[ai].x, force_per_cos * dpi.x);
    atomic_add_force(&dvelocities[ai].y, force_per_cos * dpi.y);
    atomic_add_force(&dvelocities[ai].z, force_per_cos * dpi.z);

    atomic_add_force(&dvelocities[al].x, force_per_cos * dpl.x);
    atomic_add_force(&dvelocities[al].y, force_per_cos * dpl.y);
    atomic_add_force(&dvelocities[al].z, force_per_cos * dpl.z);

    atomic_add_force(&dvelocities[aj].x, force_per_cos * dpj.x);
    atomic_add_force(&dvelocities[aj].y, force_per_cos * dpj.y);
    atomic_add_force(&dvelocities[aj].z, force_per_cos * dpj.z);

    atomic_add_force(&dvelocities[ak].x, force_per_cos * dpk.x);
    atomic_add_force(&dvelocities[ak].y, force_per_cos * dpk.y);
    atomic_add_force(&dvelocities[ak].z, force_per_cos * dpk.z);
}

__global__ void bonded_kernel(
    int n_bond, int n_angle, int n_torsion, int n_improper, int n_special,
    const bond_idx_t* bond_ids, const cbond_t* bond_p, const int* bond_es, const int* bond_state,
    const angle_idx_t* angl_ids, const dparam2_t* angl_p, const int* angl_es, const int* angl_state, const morse_coupling_t* angl_couplings,
    const dihe_idx_t* tor_ids, const torsion_param_t* tor_p, const int* tor_es, const int* tor_state, const morse_coupling_t* tor_couplings,
    const dihe_idx_t* imp_ids, const dparam2_t* imp_p, const int* imp_es, const int* imp_state, const morse_coupling_t* imp_couplings, bool imp_periodic,
    const special_pair_term_t* special_pairs, foreign_targets_t foreign, bool energy_step, RestScale rest, int n_states,
    const double* lambdas, const coord_t* coords, dvel_t* dvel,
    energy_accum_t* e) {
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid < n_bond) {
        compute_bond(tid, bond_ids, bond_p, bond_es, bond_state, foreign, n_states, lambdas, coords, dvel, e, energy_step);
        return;
    }
    tid -= n_bond;
    if (tid < n_angle) {
        compute_angle(tid, angl_ids, angl_p, angl_es, angl_state, angl_couplings, lambdas, coords, dvel, e, energy_step);
        return;
    }
    tid -= n_angle;
    if (tid < n_torsion) {
        compute_torsion(tid, tor_ids, tor_p, tor_es, tor_state, tor_couplings, lambdas, coords, dvel, e, rest.full, energy_step);
        return;
    }
    tid -= n_torsion;
    if (tid < n_improper) {
        compute_improper(tid, imp_ids, imp_p, imp_es, imp_state, imp_couplings, imp_periodic, lambdas, coords, dvel, e, energy_step);
        return;
    }
    tid -= n_improper;
    if (tid < n_special) {
        compute_special_pair(tid, special_pairs, foreign, energy_step, rest, n_states, lambdas, coords, dvel, e);
        return;
    }
}
}  // namespace

void CudaBondedForce::init_backend(Context& ctx) {
}

void CudaBondedForce::calc(Context& ctx) {
    if (!enabled()) return;

    const int n_bond = data_.bond.n;
    const int n_angle = data_.angle.n;
    const int n_torsion = data_.torsion.n;
    const int n_improper = data_.improper.n;
    const int n_special = data_.special_pairs.n;
    const int total = n_bond + n_angle + n_torsion + n_improper + n_special;

    const int block = 256;
    const int grid = (total + block - 1) / block;

    bonded_kernel<<<grid, block>>>(
        n_bond, n_angle, n_torsion, n_improper, n_special,
        data_.bond.ids->gpu_data_p, data_.bond.params->gpu_data_p, data_.bond.eslot->gpu_data_p, data_.bond.state->gpu_data_p,
        data_.angle.ids->gpu_data_p, data_.angle.params->gpu_data_p, data_.angle.eslot->gpu_data_p, data_.angle.state->gpu_data_p, data_.angle.couplings->gpu_data_p,
        data_.torsion.ids->gpu_data_p, data_.torsion.params->gpu_data_p, data_.torsion.eslot->gpu_data_p, data_.torsion.state->gpu_data_p, data_.torsion.couplings->gpu_data_p,
        data_.improper.ids->gpu_data_p, data_.improper.params->gpu_data_p, data_.improper.eslot->gpu_data_p, data_.improper.state->gpu_data_p, data_.improper.couplings->gpu_data_p, data_.improper.topology_periodic,
        data_.special_pairs.terms->gpu_data_p, ctx.foreign_targets, ctx.energy_step, ctx.rest_scale, ctx.n_lambdas(),
        ctx.lambdas->gpu_data_p, ctx.coords->gpu_data_p, ctx.dvelocities->gpu_data_p, ctx.energy.device());
}