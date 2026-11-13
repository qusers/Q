"""Atom mappings (cores) for hybrid topologies, following OpenFE or timemachine rules.

Both modes start from a geometry-based Kartograf mapping of the two (pre-aligned) ligand
poses and then apply the post-processing each reference code applies on top of its
mapper, plus the restrictions Q itself needs:

Q-specific (both modes)
    * hydrogens map only onto hydrogens: a Q atom has one mass, and X-H bonds are SHAKEn;
    * the core keeps the same bond graph in A and B (no ring opening/closing in the core);
    * the core is one connected fragment.

``openfe``
    Kartograf with the defaults OpenFE uses (0.95 A cutoff, H mapped on H only, exact ring
    matches, partial fused rings allowed, no bond breaks), followed by the checks in
    ``RelativeHybridTopologyProtocol._validate_mapping`` (no core bond breaks in either
    direction, >= 4 mapped heavy atoms unless a ligand is tiny, no single<->triple bond
    mappings) and OpenFE's constraint demapping (``_remove_constraints``): a mapped
    hydrogen whose X-H equilibrium length differs between A and B is unmapped, since
    constrained bonds cannot change length.

``tmd``
    timemachine's ``get_cores`` is a distance-filtered maximum common substructure search
    with a 1.2 A cutoff for ring atoms, no element filter, no complete-ring requirement and
    a chirality filter. We approximate it with Kartograf at a 1.2 A cutoff without the
    exact-ring-match filter, then reject mapped tetrahedral centres whose chirality flips.
    Deviation: timemachine keeps H atoms mapped when their X-H length changes (it has no
    constraints); Q SHAKEs X-H bonds with a length fixed at the start of each run, so such
    hydrogens are demapped as in OpenFE.

Restraint-based core (``core_method``, either mode)
    The Kartograf mapping can be shrunk with the dual-topology ``RestraintSetter`` rules
    (e.g. ``heavyatom_p``): ring systems are shared only when fully equivalent, so a ring
    fusion present in only one ligand stays wholly unique to that ligand.

Attribution
    Written for Q, following rules designed by other projects whose source was consulted;
    Q is not affiliated with or endorsed by them. The ``tmd`` rules follow timemachine
    (https://github.com/proteneer/timemachine, Copyright 2019-2025 Relay Therapeutics,
    Apache License 2.0; ``timemachine/fe/atom_mapping.py``). The ``openfe`` rules follow
    OpenFE (https://github.com/OpenFreeEnergy/openfe, Copyright (c) 2022 OpenFreeEnergy,
    MIT License; ``RelativeHybridTopologyProtocol`` in
    ``src/openfe/protocols/openmm_rfe/hybridtop_protocols.py`` and ``_remove_constraints`` in
    ``_rfe_utils/topologyhelpers.py``). Licence texts are in ``THIRD_PARTY_NOTICES.md`` at the
    repository root.
"""

from __future__ import annotations

import itertools
import re
from importlib.metadata import version
from pathlib import Path

import numpy as np
from rdkit import Chem

from .hybrid_topology import HybridMode, LigandParameters
from .logger import logger

OPENFE_MAX_DISTANCE = 0.95
TMD_MAX_DISTANCE = 1.2
MIN_MAPPED_HEAVY_ATOMS = 4
# First Kartograf release with both `allow_partial_fused_rings` (1.1.0) and `allow_bond_breaks` (1.2.0).
MIN_KARTOGRAF_VERSION = (1, 2, 0)


def require_kartograf() -> None:
    """Fail with an actionable message if the installed Kartograf is too old for hybrid topologies."""
    installed = version("kartograf")
    parsed = tuple(int(x) for x in re.findall(r"\d+", installed)[:3])
    if parsed < MIN_KARTOGRAF_VERSION:
        required = ".".join(map(str, MIN_KARTOGRAF_VERSION))
        raise RuntimeError(
            f"Hybrid topologies need kartograf>={required}, but {installed} is installed. Update it with "
            f'`micromamba install -c conda-forge "kartograf>={required}"`.'
        )


def load_sdf(path: str | Path) -> Chem.Mol:
    mol = Chem.MolFromMolFile(str(path), removeHs=False)
    if mol is None:
        raise ValueError(f"Could not read {path}")
    return mol


def check_sdf_matches_lib(mol: Chem.Mol, lig: LigandParameters) -> None:
    """The .sdf atom order must match the .lib/.pdb order used for the hybrid."""
    if mol.GetNumAtoms() != lig.n_atoms:
        raise ValueError(f"{lig.name}.sdf has {mol.GetNumAtoms()} atoms but {lig.name}.lib has {lig.n_atoms}")
    for atom, lib_atom in zip(mol.GetAtoms(), lig.atoms):
        if atom.GetSymbol() != lib_atom.element:
            raise ValueError(
                f"Atom {atom.GetIdx() + 1} is {atom.GetSymbol()} in {lig.name}.sdf but {lib_atom.name} in "
                f"{lig.name}.lib; the .sdf and .lib atom orders differ"
            )


def kartograf_mapping(
    mol_a: Chem.Mol,
    mol_b: Chem.Mol,
    mode: HybridMode,
    atom_max_distance: float | None,
    allow_bond_changes: bool = False,
) -> dict[int, int]:
    from gufe import SmallMoleculeComponent
    from kartograf import KartografAtomMapper

    require_kartograf()
    if mode == "openfe":
        kwargs = dict(
            atom_max_distance=atom_max_distance or OPENFE_MAX_DISTANCE,
            atom_map_hydrogens=True,
            map_hydrogens_on_hydrogens_only=True,
            map_exact_ring_matches_only=True,
            allow_partial_fused_rings=True,
            allow_bond_breaks=False,
        )
    else:
        kwargs = dict(
            atom_max_distance=atom_max_distance or TMD_MAX_DISTANCE,
            atom_map_hydrogens=True,
            map_hydrogens_on_hydrogens_only=True,
            map_exact_ring_matches_only=False,
            allow_partial_fused_rings=True,
            allow_bond_breaks=False,
        )
    if allow_bond_changes:
        # Let ring atoms map onto chain atoms (ring opening/closing) and keep core bonds
        # that exist in only one ligand; validity is checked after the mapping.
        kwargs.update(map_exact_ring_matches_only=False, allow_bond_breaks=True)
    mapper = KartografAtomMapper(**kwargs)
    comp_a = SmallMoleculeComponent.from_rdkit(mol_a)
    comp_b = SmallMoleculeComponent.from_rdkit(mol_b)
    mapping = next(mapper.suggest_mappings(comp_a, comp_b))
    return {int(k): int(v) for k, v in mapping.componentA_to_componentB.items()}


# --------------------------------------------------------------------------------------
# Post-processing
# --------------------------------------------------------------------------------------


def restraint_core_filter(
    lig_a: LigandParameters,
    lig_b: LigandParameters,
    mol_a: Chem.Mol,
    mol_b: Chem.Mol,
    mapping: dict[int, int],
    core_method: str,
) -> dict[int, int]:
    """Keep only the core atoms ``RestraintSetter`` would restrain with ``core_method``.

    ``core_method`` is a ``--restraint_method`` string such as ``heavyatom_p``. The heavy-atom
    part of ``mapping`` is passed to ``RestraintSetter`` in place of its own Kartograf mapping,
    so ring systems (fused rings merged into one system) are shared only when they are fully
    equivalent in both ligands, together with the substituents that match atom by atom. A ring
    fusion present in only one ligand then stays unmapped and the whole ring system is unique to
    its own ligand, as in the dual topology. A mapped hydrogen is kept when its heavy atom is.
    """
    from .CLI.utils import parse_restraint_method
    from .restraints.restraint_setter import RestraintSetter

    if core_method == "overlap":
        raise ValueError("`overlap` does not define an atom mapping and cannot select a hybrid core")
    params = parse_restraint_method(core_method)
    params.pop("kartograf_max_atom_distance", None)
    if params.get("kartograf_native"):
        return dict(mapping)

    def is_h(lig, i):
        return lig.atoms[i].element == "H"

    heavy = {a: b for a, b in mapping.items() if not is_h(lig_a, a) and not is_h(lig_b, b)}
    setter = RestraintSetter(mol_a, mol_b, atom_mapping=heavy)
    kept = {int(a): int(b) for a, b in setter.set_restraints(**params).items()}
    kept = {a: b for a, b in kept.items() if heavy.get(a) == b}

    def parent(lig, h):
        return next(x for bond in lig.bonds if h in bond for x in bond if x != h)

    out = dict(kept)
    for a, b in mapping.items():
        if is_h(lig_a, a) and is_h(lig_b, b) and kept.get(parent(lig_a, a)) == parent(lig_b, b):
            out[a] = b
    dropped = [lig_a.atoms[a].name for a in heavy if a not in kept]
    if dropped:
        logger.info(f"Hybrid core ({core_method}): unmapping heavy atoms {dropped} of {lig_a.name}")
    return dict(sorted(out.items()))


def _bond_set(lig: LigandParameters) -> set[frozenset]:
    return {frozenset(b) for b in lig.bonds}


def drop_hydrogen_heavy_pairs(lig_a, lig_b, mapping) -> dict[int, int]:
    out = {}
    for i, j in mapping.items():
        if (lig_a.atoms[i].element == "H") != (lig_b.atoms[j].element == "H"):
            logger.debug(f"Unmapping H/heavy pair {lig_a.atoms[i].name}->{lig_b.atoms[j].name}")
            continue
        out[i] = j
    return out


def enforce_core_bonds(lig_a, lig_b, mapping, allow_heavy_changes: bool = False) -> dict[int, int]:
    """Iteratively unmap atoms until every core pair is bonded in both or neither ligand.

    The atom involved in the most inconsistent pairs is removed first (hydrogens before
    heavy atoms on ties). With ``allow_heavy_changes`` only pairs involving a hydrogen
    must be consistent; heavy-atom bonds may then differ between the ligands.
    """
    mapping = dict(mapping)
    bonds_a, bonds_b = _bond_set(lig_a), _bond_set(lig_b)
    while True:
        bad: dict[int, int] = {}
        for i1, i2 in itertools.combinations(mapping, 2):
            if allow_heavy_changes and "H" not in (lig_a.atoms[i1].element, lig_a.atoms[i2].element):
                continue
            if (frozenset((i1, i2)) in bonds_a) != (frozenset((mapping[i1], mapping[i2])) in bonds_b):
                bad[i1] = bad.get(i1, 0) + 1
                bad[i2] = bad.get(i2, 0) + 1
        if not bad:
            return mapping
        worst = max(bad, key=lambda x: (bad[x], lig_a.atoms[x].element == "H", -x))
        logger.debug(f"Unmapping {lig_a.atoms[worst].name}: core bond changes between ligands")
        del mapping[worst]


def largest_connected_core(lig_a, mapping) -> dict[int, int]:
    bonds = _bond_set(lig_a)
    core = set(mapping)
    best: set[int] = set()
    seen: set[int] = set()
    for start in sorted(core):
        if start in seen:
            continue
        comp, stack = set(), [start]
        while stack:
            x = stack.pop()
            if x in comp:
                continue
            comp.add(x)
            stack.extend(y for y in core if y not in comp and frozenset((x, y)) in bonds)
        seen |= comp
        heavy = lambda s: sum(lig_a.atoms[x].element != "H" for x in s)  # noqa: E731
        if (heavy(comp), len(comp)) > (heavy(best), len(best)):
            best = comp
    dropped = core - best
    if dropped:
        logger.debug(f"Dropping {len(dropped)} mapped atoms outside the largest connected core")
    return {i: mapping[i] for i in sorted(best)}


def demap_changing_hydrogen_bonds(lig_a, lig_b, mapping, tolerance: float = 1e-3) -> dict[int, int]:
    """OpenFE ``_remove_constraints``: unmap H atoms whose X-H bond length changes.

    ``tolerance`` (A) absorbs the rounding of the .prm files: the same force-field length can be
    written as 1.019 in one ligand's .prm and 1.0187 in another's.
    """
    mapping = dict(mapping)
    for i, j in list(mapping.items()):
        if lig_a.atoms[i].element != "H":
            continue
        nbr_a = next(x for b in lig_a.bonds for x in b if i in b and x != i)
        nbr_b = next(x for b in lig_b.bonds for x in b if j in b and x != j)
        if mapping.get(nbr_a) != nbr_b:
            continue  # handled by the core-bond check
        r_a = lig_a.bond_param(i, nbr_a)[1]
        r_b = lig_b.bond_param(j, nbr_b)[1]
        if abs(r_a - r_b) > tolerance:
            logger.debug(
                f"Unmapping {lig_a.atoms[i].name}->{lig_b.atoms[j].name}: X-H length changes "
                f"({r_a:.4f} -> {r_b:.4f} A) and constrained bonds cannot change length"
            )
            del mapping[i]
    return mapping


def check_single_triple_bonds(mol_a: Chem.Mol, mol_b: Chem.Mol, mapping) -> None:
    """OpenFE ``_check_for_single_to_triple_bond_mappings``."""
    for bond in mol_a.GetBonds():
        i, k = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if i in mapping and k in mapping:
            bond_b = mol_b.GetBondBetweenAtoms(mapping[i], mapping[k])
            if bond_b is None:
                continue
            orders = {bond.GetBondType(), bond_b.GetBondType()}
            if orders == {Chem.BondType.SINGLE, Chem.BondType.TRIPLE}:
                raise ValueError(
                    f"Mapping turns a single bond into a triple bond (atoms {i + 1}-{k + 1}); OpenFE rejects such "
                    "mappings because the dummy valence terms cannot accommodate it"
                )


def check_min_mapped_heavy_atoms(lig_a, lig_b, mapping) -> None:
    """OpenFE ``_check_minimum_number_of_mapped_atoms``."""
    heavy_a = sum(a.element != "H" for a in lig_a.atoms)
    heavy_b = sum(a.element != "H" for a in lig_b.atoms)
    mapped_heavy = sum(lig_a.atoms[i].element != "H" for i in mapping)
    required = 1 if min(heavy_a, heavy_b) < 6 else MIN_MAPPED_HEAVY_ATOMS
    if mapped_heavy < required:
        raise ValueError(
            f"Only {mapped_heavy} heavy atoms mapped between {lig_a.name} and {lig_b.name}; need >= {required}"
        )


def _signed_volume(center, n1, n2, n3) -> float:
    v1, v2, v3 = n1 - center, n2 - center, n3 - center
    return float(np.dot(v1, np.cross(v2, v3)))


def chirality_flips(lig_a, lig_b, mapping) -> list[int]:
    """Core atoms with four neighbours whose mapped-neighbour orientation is inverted.

    Mirrors timemachine's ``enforce_chiral`` (applied to every 4-coordinate centre).
    """
    if lig_a.coords is None or lig_b.coords is None:
        return []
    nbrs_a = {i: [] for i in range(lig_a.n_atoms)}
    for x, y in lig_a.bonds:
        nbrs_a[x].append(y)
        nbrs_a[y].append(x)
    flips = []
    for c in mapping:
        if len(nbrs_a[c]) != 4:
            continue
        mapped = [n for n in nbrs_a[c] if n in mapping][:3]
        if len(mapped) < 3:
            continue
        va = _signed_volume(*(lig_a.coords[x] for x in (c, *mapped)))
        vb = _signed_volume(*(lig_b.coords[mapping[x]] for x in (c, *mapped)))
        if va * vb < 0:
            flips.append(c)
    return flips


def hybrid_core_mapping(
    lig_a: LigandParameters,
    lig_b: LigandParameters,
    sdf_a: str | Path,
    sdf_b: str | Path,
    mode: HybridMode,
    atom_max_distance: float | None = None,
    mapping: dict[int, int] | None = None,
    allow_bond_changes: bool = False,
    core_method: str = "kartograf",
) -> dict[int, int]:
    """Compute (or sanitise a given) core mapping ``{A index: B index}`` for a hybrid topology.

    ``allow_bond_changes`` keeps core atoms whose heavy-atom bonds differ between the two
    ligands (e.g. isopropyl -> cyclopropyl ring closure); the hybrid then switches each
    such bond on only in its own state.

    ``core_method`` is ``kartograf`` (keep the mode's Kartograf mapping) or a restraint method
    such as ``heavyatom_p``, which shrinks the core with :func:`restraint_core_filter`.
    """
    mol_a, mol_b = load_sdf(sdf_a), load_sdf(sdf_b)
    check_sdf_matches_lib(mol_a, lig_a)
    check_sdf_matches_lib(mol_b, lig_b)
    if mapping is None:
        mapping = kartograf_mapping(mol_a, mol_b, mode, atom_max_distance, allow_bond_changes)
    n_initial = len(mapping)
    mapping = drop_hydrogen_heavy_pairs(lig_a, lig_b, mapping)
    filtered = None
    if core_method != "kartograf":
        mapping = restraint_core_filter(lig_a, lig_b, mol_a, mol_b, mapping, core_method)
        filtered = dict(mapping)
    # OpenFE does this because of constraints. timemachine has no constraints, but Q SHAKEs
    # X-H bonds and only sets the constraint length once (at the start of a run), which
    # would be wrong during non-equilibrium switching, so we demap in both modes.
    mapping = demap_changing_hydrogen_bonds(lig_a, lig_b, mapping)
    for _ in range(lig_a.n_atoms):
        mapping = enforce_core_bonds(lig_a, lig_b, mapping, allow_heavy_changes=allow_bond_changes)
        mapping = largest_connected_core(lig_a, mapping)
        flips = chirality_flips(lig_a, lig_b, mapping) if mode == "tmd" else []
        if not flips:
            break
        for c in flips:
            # Usually a permutation of equivalent hydrogens (e.g. a methyl becoming a CH-R);
            # unmapping those keeps the heavy-atom core. Otherwise drop the centre itself.
            mapped_h = [
                x
                for bond in lig_a.bonds
                if c in bond
                for x in bond
                if x != c and x in mapping and lig_a.atoms[x].element == "H"
            ]
            drop = mapped_h or [c]
            logger.info(
                f"Chirality around {lig_a.atoms[c].name} is inverted between {lig_a.name} and {lig_b.name}; "
                f"unmapping {[lig_a.atoms[x].name for x in drop]}"
            )
            for x in drop:
                mapping.pop(x, None)
    if filtered is not None:
        lost = [lig_a.atoms[a].name for a in filtered if a not in mapping and lig_a.atoms[a].element != "H"]
        if lost:
            logger.warning(
                f"Hybrid core ({core_method}): {lost} of {lig_a.name} would be restrained in the dual "
                "topology but are unique atoms here (core bond changes, chirality or a disconnected "
                "core fragment)"
            )
    check_min_mapped_heavy_atoms(lig_a, lig_b, mapping)
    check_single_triple_bonds(mol_a, mol_b, mapping)
    logger.info(
        f"Hybrid core ({mode}): {len(mapping)} mapped atoms ({n_initial} proposed by Kartograf) between "
        f"{lig_a.name} ({lig_a.n_atoms} atoms) and {lig_b.name} ({lig_b.n_atoms} atoms)"
    )
    return dict(sorted(mapping.items()))
