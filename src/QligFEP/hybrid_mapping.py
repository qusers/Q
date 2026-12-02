"""Atom mapping (the shared core) for hybrid topologies.

The core starts from a geometry-based Kartograf mapping of the two (pre-aligned) ligand
poses: atoms within 1.2 A of each other may be mapped, elements may change and a ring may
be mapped in part. It is then reduced until it satisfies what the hybrid needs:

* hydrogens map only onto hydrogens: a Q atom has one mass, and X-H bonds are SHAKEn;
* a mapped hydrogen whose X-H equilibrium length differs between the ligands is unmapped,
  because Q fixes the length of a constrained bond at the start of a run;
* the core keeps the same bond graph in both ligands (no ring opening or closing in the
  core), unless ``allow_bond_changes`` is set;
* the core is one connected fragment;
* no mapped four-coordinate centre has its chirality inverted between the two poses;
* no mapped torsion about a bond that cannot rotate (double, aromatic, or the C-N bond of an
  amide, urea, carbamate or thioamide) is cis in one ligand and trans in the other. The core
  has one set of coordinates, so such a mapping would simulate one ligand as its other E/Z
  isomer or amide rotamer. The offending substituent is unmapped: it is then a dummy in one
  state and a separate atom in the other.

Mappings with fewer than four mapped heavy atoms, or that turn a single bond into a triple
bond, are rejected.

Acknowledgement
    Rejecting chirality inversions and cis/trans flips in the core follows timemachine
    (https://github.com/proteneer/timemachine, Relay Therapeutics), whose flip rule covers
    double and aromatic bonds and amides with a carbon on the carbonyl; unmapping hydrogens with
    a changing constrained bond and the two rejection rules follow OpenFE's relative hybrid
    topology protocol (https://github.com/OpenFreeEnergy/openfe). The mapping itself is
    computed by Kartograf (https://github.com/OpenFreeEnergy/kartograf). The code in this
    module was written for Q.
"""

from __future__ import annotations

import itertools
import re
from importlib.metadata import version
from pathlib import Path

import numpy as np
from rdkit import Chem

from .hybrid_topology import LigandParameters
from .logger import logger

DEFAULT_MAX_DISTANCE = 1.2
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
    atom_max_distance: float | None = None,
    allow_bond_changes: bool = False,
) -> dict[int, int]:
    from gufe import SmallMoleculeComponent
    from kartograf import KartografAtomMapper

    require_kartograf()
    # With `allow_bond_changes`, core bonds that exist in only one ligand are kept (ring
    # opening/closing); validity is checked after the mapping.
    mapper = KartografAtomMapper(
        atom_max_distance=atom_max_distance or DEFAULT_MAX_DISTANCE,
        atom_map_hydrogens=True,
        map_hydrogens_on_hydrogens_only=True,
        map_exact_ring_matches_only=False,
        allow_partial_fused_rings=True,
        allow_bond_breaks=allow_bond_changes,
    )
    components = [SmallMoleculeComponent.from_rdkit(mol) for mol in (mol_a, mol_b)]
    mapping = next(mapper.suggest_mappings(*components))
    return {int(k): int(v) for k, v in mapping.componentA_to_componentB.items()}


# --------------------------------------------------------------------------------------
# Post-processing
# --------------------------------------------------------------------------------------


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
    """Unmap H atoms whose X-H bond length changes (constrained bonds cannot change length).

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
    """Reject mappings in which a core bond is single in one ligand and triple in the other."""
    single_triple = {Chem.BondType.SINGLE, Chem.BondType.TRIPLE}
    for i, k in itertools.combinations(sorted(mapping), 2):
        bond_a = mol_a.GetBondBetweenAtoms(i, k)
        bond_b = mol_b.GetBondBetweenAtoms(mapping[i], mapping[k])
        if bond_a is None or bond_b is None:
            continue
        if {bond_a.GetBondType(), bond_b.GetBondType()} == single_triple:
            raise ValueError(
                f"Mapping turns a single bond into a triple bond (atoms {i + 1}-{k + 1}); the bonded terms "
                "of the dummy atoms cannot accommodate it"
            )


def check_min_mapped_heavy_atoms(lig_a, lig_b, mapping) -> None:
    """Reject mappings with too few mapped heavy atoms (one is enough for a tiny ligand)."""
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

    The handedness of the first three mapped neighbours around the centre is compared between
    the two poses; it applies to every four-coordinate centre, stereocentre or not.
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


# N-C bond of an amide, urea, carbamate or thioamide: rotation about it is too slow to sample.
_AMIDE_LIKE = Chem.MolFromSmarts("[NX3]-[CX3]=[OX1,SX1]")


def rigid_bonds(mol: Chem.Mol) -> set[frozenset[int]]:
    """Bonds of ``mol`` that do not rotate during a simulation: double, aromatic and amide-like."""
    rigid = {
        frozenset((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
        for b in mol.GetBonds()
        if b.GetIsAromatic() or b.GetBondType() == Chem.BondType.DOUBLE
    }
    rigid |= {frozenset(match[:2]) for match in mol.GetSubstructMatches(_AMIDE_LIKE)}
    return rigid


def _same_side(xyz, i: int, j: int, k: int, m: int) -> float | None:
    """Positive if i and m are on the same side of the bond j-k (cis), negative if opposite.

    ``None`` if i-j-k or j-k-m is linear, where cis and trans are undefined.
    """
    axis = xyz[k] - xyz[j]
    axis = axis / np.linalg.norm(axis)
    off_i = (xyz[i] - xyz[j]) - np.dot(xyz[i] - xyz[j], axis) * axis
    off_m = (xyz[m] - xyz[k]) - np.dot(xyz[m] - xyz[k], axis) * axis
    if min(np.linalg.norm(off_i), np.linalg.norm(off_m)) < 0.1:
        return None
    return float(np.dot(off_i, off_m))


def planar_torsion_flips(mol_a: Chem.Mol, mol_b: Chem.Mol, mapping) -> list[tuple[int, int, int, int]]:
    """Mapped torsions i-j-k-m (indices in A) that are cis in one ligand and trans in the other.

    Only torsions about a bond j-k that is rigid in both ligands (:func:`rigid_bonds`) are
    compared, each in its own ligand's conformer.
    """
    xyz_a, xyz_b = mol_a.GetConformer().GetPositions(), mol_b.GetConformer().GetPositions()
    rigid_b = rigid_bonds(mol_b)

    def mapped_neighbours(atom: int, other: int) -> list[int]:
        return [
            n.GetIdx()
            for n in mol_a.GetAtomWithIdx(atom).GetNeighbors()
            if n.GetIdx() != other and n.GetIdx() in mapping
        ]

    flips = []
    for j, k in map(sorted, rigid_bonds(mol_a)):
        if j not in mapping or k not in mapping or frozenset((mapping[j], mapping[k])) not in rigid_b:
            continue
        for i, m in itertools.product(mapped_neighbours(j, k), mapped_neighbours(k, j)):
            if i == m:
                continue
            image = [mapping[x] for x in (i, j, k, m)]
            if (
                mol_b.GetBondBetweenAtoms(image[0], image[1]) is None
                or mol_b.GetBondBetweenAtoms(image[2], image[3]) is None
            ):
                continue
            side_a, side_b = _same_side(xyz_a, i, j, k, m), _same_side(xyz_b, *image)
            if side_a is not None and side_b is not None and side_a * side_b < 0:
                flips.append((i, j, k, m))
    return flips


def planar_flips_to_unmap(mol_a: Chem.Mol, mol_b: Chem.Mol, mapping) -> list[int]:
    """Atoms (indices in A) to unmap to remove one cis/trans flip; empty if there is none.

    A flip about a bond j-k is removed by unmapping the flipped substituents of j or those of
    k. The end that takes fewer mapped atoms with it is chosen (each substituent counts with
    the mapped atoms that hang from it), so a hydrogen goes before a larger group.
    """
    flips = planar_torsion_flips(mol_a, mol_b, mapping)
    if not flips:
        return []
    _, j, k, _ = flips[0]
    ends = {
        j: {i for i, j2, k2, _ in flips if (j2, k2) == (j, k)},
        k: {m for _, j2, k2, m in flips if (j2, k2) == (j, k)},
    }

    def cost(end: int) -> int:
        branch, todo = {end}, list(ends[end])
        while todo:
            x = todo.pop()
            if x in branch:
                continue
            branch.add(x)
            todo.extend(n.GetIdx() for n in mol_a.GetAtomWithIdx(x).GetNeighbors() if n.GetIdx() in mapping)
        return len(branch)

    return sorted(ends[min(ends, key=lambda end: (cost(end), end))])


def hybrid_core_mapping(
    lig_a: LigandParameters,
    lig_b: LigandParameters,
    sdf_a: str | Path,
    sdf_b: str | Path,
    atom_max_distance: float | None = None,
    mapping: dict[int, int] | None = None,
    allow_bond_changes: bool = False,
) -> dict[int, int]:
    """Compute (or sanitise a given) core mapping ``{A index: B index}`` for a hybrid topology.

    ``allow_bond_changes`` keeps core atoms whose heavy-atom bonds differ between the two
    ligands (e.g. isopropyl -> cyclopropyl ring closure); the hybrid then switches each
    such bond on only in its own state.
    """
    mol_a, mol_b = load_sdf(sdf_a), load_sdf(sdf_b)
    check_sdf_matches_lib(mol_a, lig_a)
    check_sdf_matches_lib(mol_b, lig_b)
    if mapping is None:
        mapping = kartograf_mapping(mol_a, mol_b, atom_max_distance, allow_bond_changes)
    n_initial = len(mapping)
    mapping = drop_hydrogen_heavy_pairs(lig_a, lig_b, mapping)
    # Q SHAKEs X-H bonds and only sets the constraint length once (at the start of a run),
    # which would be wrong during non-equilibrium switching.
    mapping = demap_changing_hydrogen_bonds(lig_a, lig_b, mapping)
    for _ in range(lig_a.n_atoms):
        mapping = enforce_core_bonds(lig_a, lig_b, mapping, allow_heavy_changes=allow_bond_changes)
        mapping = largest_connected_core(lig_a, mapping)
        flips = chirality_flips(lig_a, lig_b, mapping)
        if not flips:
            flipped = planar_flips_to_unmap(mol_a, mol_b, mapping)
            if not flipped:
                break
            logger.info(
                f"{[lig_a.atoms[x].name for x in flipped]} of {lig_a.name} are cis in one ligand and trans in "
                "the other about a bond that cannot rotate; unmapping them"
            )
            for x in flipped:
                del mapping[x]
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
    check_min_mapped_heavy_atoms(lig_a, lig_b, mapping)
    check_single_triple_bonds(mol_a, mol_b, mapping)
    logger.info(
        f"Hybrid core: {len(mapping)} mapped atoms ({n_initial} proposed by Kartograf) between "
        f"{lig_a.name} ({lig_a.n_atoms} atoms) and {lig_b.name} ({lig_b.n_atoms} atoms)"
    )
    return dict(sorted(mapping.items()))
