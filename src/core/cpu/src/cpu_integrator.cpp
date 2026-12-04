#include "cpu_integrator.h"

#include "cpu_force_accumulation.h"
#include "langevin.h"

void CpuIntegrator::step(Context& ctx) {
    const auto* winv = ctx.winv->cpu_data_p;
    auto& coords = ctx.coords->cpu_data_p;
    auto& velocities = ctx.velocities->cpu_data_p;
    auto& dvelocities = ctx.dvelocities->cpu_data_p;
    auto* xcoords = data_.xcoords->cpu_data_p;
    const auto* excluded = ctx.excluded->cpu_data_p;

    const double* temperature_results = temperature_->data().results->cpu_data_p;
    const langevin_step_t langevin = next_langevin_step(ctx.md, ctx.langevin_steps);

    for (int i = 0; i < ctx.n_atoms; i++) {
        const double winv_i = winv[i];

        double scale;
        double kick[3] = {0.0, 0.0, 0.0};
        if (langevin.on) {
            scale = langevin.c1;
            langevin_normals(langevin.key, i, kick);
            const double size = langevin.c2 * sqrt(winv_i);
            kick[0] *= size;
            kick[1] *= size;
            kick[2] *= size;
        } else {
            scale = excluded[i]                ? temperature_results[R_TSCALE_EXCL]
                    : (i < ctx.n_atoms_solute) ? temperature_results[R_TSCALE_SOL]
                                               : temperature_results[R_TSCALE_SLV];
        }

        const double fx = force_from_accum(dvelocities[i].x);
        const double fy = force_from_accum(dvelocities[i].y);
        const double fz = force_from_accum(dvelocities[i].z);

        velocities[i].x = (velocities[i].x - fx * ctx.dt * winv_i) * scale + kick[0];
        velocities[i].y = (velocities[i].y - fy * ctx.dt * winv_i) * scale + kick[1];
        velocities[i].z = (velocities[i].z - fz * ctx.dt * winv_i) * scale + kick[2];

        xcoords[i].x = coords[i].x;
        xcoords[i].y = coords[i].y;
        xcoords[i].z = coords[i].z;

        coords[i].x += velocities[i].x * ctx.dt;
        coords[i].y += velocities[i].y * ctx.dt;
        coords[i].z += velocities[i].z * ctx.dt;
    }

    if (constraint_force_->data().n_constraints > 0) {
        constraint_force_->apply(ctx, *data_.xcoords);
        for (int i = 0; i < ctx.n_atoms; i++) {
            velocities[i].x = (coords[i].x - xcoords[i].x) / ctx.dt;
            velocities[i].y = (coords[i].y - xcoords[i].y) / ctx.dt;
            velocities[i].z = (coords[i].z - xcoords[i].z) / ctx.dt;
        }
    }
}
