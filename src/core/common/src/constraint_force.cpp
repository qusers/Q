#include "constraint_force.h"

#include <algorithm>
#include <set>
#include <string>
#include <vector>

#include "qgpu_error.h"

namespace {
int molecule_of(const Context& ctx, int atom) {
    const auto& starts = ctx.molecules;
    const auto it = std::upper_bound(starts.begin(), starts.end(), atom);
    return std::max(0, static_cast<int>(it - starts.begin()) - 1);
}

}  // namespace

void ConstraintForce::init(Context& ctx, const ParseResult& parsed) {
    build_constraints(ctx, parsed);
    init_backend(ctx);
}

void ConstraintForce::build_constraints(Context& ctx, const ParseResult& parsed) {
    /*
    Mirrors Q6 init_shake (md.f90):
      1. Topology bonds redefined in [change_bonds] are never auto-constrained
         (Q6 sets their code to 0 before init_shake).
      2. Automatic constraints from shake_solvent / shake_solute / shake_hydrogens.
      3. FEP [shake_constraints]: length = sum_s lambda_s * d_s, added to the molecule of
         atom_i; an existing constraint on the same pair is overwritten, not duplicated.
    The SHAKE solvers walk constraint_bonds as one contiguous block per molecule
    (mol_n_constraints), so constraints are collected per molecule and flattened at the end.
    */
    data_.n_constraints = 0;

    int n_mols = ctx.n_molecules();

    const auto& bonds = parsed.bonds;
    const auto& cbonds = parsed.cbonds;
    const auto& heavy = ctx.heavy->cpu_data_p;
    std::vector<std::vector<ConstraintBond>> mol_bonds(n_mols);
    std::set<std::pair<int, int>> constrained_pairs;
    std::set<std::pair<int, int>> fep_only_pairs;

    // 1. Pairs redefined by [change_bonds] (code-zero records include)
    std::set<std::pair<int, int>> redefined;
    for (const auto& q_bond : parsed.q_bonds) {
        redefined.insert(std::minmax(q_bond.ai, q_bond.aj));
    }

    // 2. Automatic constraints
    int current_mol = 0;
    for (int bi = 0; bi < bonds.size(); bi++) {
        int ai = bonds[bi].ai - 1;
        int aj = bonds[bi].aj - 1;

        // get the current mol index
        while (current_mol + 1 < ctx.n_molecules() && ai + 1 >= ctx.molecules[current_mol + 1]) {
            current_mol += 1;
        }

        const auto pair = std::minmax(bonds[bi].ai, bonds[bi].aj);
        if (bonds[bi].code == 0 || redefined.count(pair)) continue;

        if ((ctx.md.constraint_hydrogens && (!heavy[ai] || !heavy[aj])) ||
            (ctx.md.constraint_solute && ai + 1 <= ctx.n_atoms_solute) ||
            (ctx.md.constraint_solvent && ai + 1 > ctx.n_atoms_solute)) {
            double dist = cbonds[bonds[bi].code - 1].b0;
            mol_bonds[current_mol].push_back(ConstraintBond{ai + 1, aj + 1, dist * dist});
            constrained_pairs.insert(pair);
        }
    }

    // 3. FEP [shake_constraints]
    const auto& q_shakes = parsed.q_shakes;
    if (!q_shakes.empty()) {
        const int n_states = ctx.n_lambdas();
        if (n_states <= 0 || q_shakes.size() % static_cast<size_t>(n_states) != 0) {
            throw InputError("[shake_constraints]: invalid state layout.");
        }

        const size_t n_extra = q_shakes.size() / static_cast<size_t>(n_states);
        const double* lambdas = ctx.lambdas->cpu_data_p;

        for (int i = 0; i < n_extra; i++) {
            const int ai = q_shakes[i].ai;  // 1-based
            const int aj = q_shakes[i].aj;  // 1-based

            const std::string where = " (" + std::to_string(ai) + ", " + std::to_string(aj) + ")";
            if (ai < 1 || ai > ctx.n_atoms || aj < 1 || aj > ctx.n_atoms || ai == aj) {
                throw InputError("[shake_constraints]: invalid atom pair" + where);
            }

            double dist = 0.0;
            for (int s = 0; s < n_states; s++) {
                const q_shake_t& row = q_shakes[s * n_extra + i];
                if (row.dist <= 0.0) {
                    throw InputError("[shake_constraints]: distance must be positive" + where);
                }
                dist += lambdas[s] * row.dist;
            }

            const double dist2 = dist * dist;

            const int mol = molecule_of(ctx, ai);
            if (molecule_of(ctx, aj) != mol) {
                throw InputError("[shake_constraints]: atoms are in different molecules" + where);
            }

            const auto pair = std::minmax(ai, aj);
            auto& list = mol_bonds[mol];

            auto same = std::find_if(list.begin(), list.end(), [&](const ConstraintBond& b) {
                return std::minmax(b.ai, b.aj) == pair;
            });
            if (same != list.end()) {
                same->dist2 = dist2;  // Q6 overwrites the automatic constraint
            } else {
                list.push_back(ConstraintBond{ai, aj, dist2});
                fep_only_pairs.insert(pair);
            }
            constrained_pairs.insert(pair);
        }
    }

    // Flatten in molecule order
    std::vector<ConstraintBond> constraint_bonds;
    std::vector<int> mol_n_constraints(n_mols, 0);
    for (int m = 0; m < n_mols; m++) {
        mol_n_constraints[m] = static_cast<int>(mol_bonds[m].size());
        constraint_bonds.insert(constraint_bonds.end(), mol_bonds[m].begin(), mol_bonds[m].end());
    }

    // upload
    data_.n_constraints = static_cast<int>(constraint_bonds.size());
    data_.constraint_bonds = HostDeviceBuffer<ConstraintBond>::from_vector(constraint_bonds, ctx.command_info.requested_gpu);
    data_.mol_n_constraints = HostDeviceBuffer<int>::from_vector(mol_n_constraints, ctx.command_info.requested_gpu);
    data_.constrained_pairs = std::move(constrained_pairs);
    data_.fep_only_pairs = std::move(fep_only_pairs);
}
