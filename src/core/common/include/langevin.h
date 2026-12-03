#pragma once

#include <cmath>
#include <cstdint>

#include "constants.h"
#include "cuda_runtime_utility.h"
#include "md_types.h"

// Langevin thermostat for the leapfrog step. After the force kick, every velocity becomes
//
//     v = c1 * v + c2 * sqrt(1 / m) * N(0, 1)
//
// with c1 = exp(-friction * dt) and c2 = sqrt(kT * (1 - c1^2)). Every atom is coupled to the
// bath on its own, so a small group of atoms cannot drift away from the target temperature.
//
// The random numbers are a function of (langevin_seed, number of the step, atom): nothing is
// stored, and two engines with different seeds get independent noise.
struct langevin_step_t {
    bool on = false;
    double c1 = 1.0;
    double c2 = 0.0;
    std::uint64_t key = 0;
};

// splitmix64: turns a counter into 64 well mixed bits.
HD inline std::uint64_t langevin_mix(std::uint64_t z) {
    z += 0x9E3779B97F4A7C15ull;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}

// Three independent standard normal numbers for one atom in one step (Box-Muller).
HD inline void langevin_normals(std::uint64_t key, int atom, double out[3]) {
    const std::uint64_t base = langevin_mix(key ^ (0xD1B54A32D192ED03ull * (static_cast<std::uint64_t>(atom) + 1)));
    double u[4];
    for (int k = 0; k < 4; k++) {
        // 53 random bits, shifted by half a step: never 0 and never 1
        u[k] = (static_cast<double>(langevin_mix(base + k) >> 11) + 0.5) * (1.0 / 9007199254740992.0);
    }
    const double two_pi = 6.283185307179586;
    const double r1 = sqrt(-2.0 * log(u[0]));
    const double r2 = sqrt(-2.0 * log(u[2]));
    out[0] = r1 * cos(two_pi * u[1]);
    out[1] = r1 * sin(two_pi * u[1]);
    out[2] = r2 * cos(two_pi * u[3]);
}

// The factors of the next step. `counter` counts the Langevin steps of this engine since it
// was created; it is not reset between runs, so a later run does not repeat the noise.
inline langevin_step_t next_langevin_step(const md_t& md, std::uint64_t& counter) {
    langevin_step_t s;
    s.on = md.thermostat == "langevin";
    if (!s.on) return s;

    const double friction_dt = md.langevin_friction * md.stepsize / 1000.0;  // friction per ps, stepsize in fs
    s.c1 = exp(-friction_dt);
    s.c2 = sqrt(Boltz * md.temperature * (1.0 - s.c1 * s.c1));
    s.key = langevin_mix(langevin_mix(static_cast<std::uint64_t>(md.langevin_seed)) + counter);
    counter++;
    return s;
}