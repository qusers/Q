"""Endpoint parameterisation of noncanonical amino acids for QresFEP-X.

Given a noncanonical residue X (SMILES of the free amino acid, or of the capped
``ACE-X-NME`` dipeptide), this module

1. builds the capped model ``ACE-X-NME`` -- the chemically explicit endpoint, not
   an artificial side-chain fragment;
2. embeds one conformer (RDKit ETKDGv3, fixed seed, MMFF94 relaxed) and assigns
   partial charges to the *whole capped molecule* (AM1-BCC via AmberTools, or a
   NAGL graph model);
3. labels the capped molecule with an OpenFF SMIRNOFF force field (Sage);
4. writes a Q library entry and a Q parameter fragment for residue X only, named
   and connected (``head N`` / ``tail C``) like the canonical residues of the host
   protein force field (OPLS-AA/M, the force field QresFEP runs with), plus a JSON
   provenance record and a JSON *endpoint state* (per-atom type/charge/LJ and
   per-term bonded parameters) for a generic topology-diff engine.

Backbone treatment -- the decision that matters for FEP
-------------------------------------------------------
Two modes are implemented; :data:`BACKBONE_MODES` documents them.

``"opls"`` (default)
    N/H/CA/HA/C/O keep the host OPLS-AA/M atom types *and* charges (those of
    ALA, or of PRO for an N-substituted residue).  The side chain carries OpenFF
    types and charges; the OpenFF side-chain charges are shifted uniformly so that
    the residue's net charge is the integer formal charge (the size of the shift is
    recorded).  Bonded terms entirely among host-typed atoms come from the host
    ``.prm`` (they are already there); every term that touches a side-chain atom --
    including the mixed ones such as N-CA-CB or C-N-CA-CB -- comes from OpenFF.
    Consequence: when mutating an OPLS canonical residue into X, the backbone atoms
    are Hamiltonian-identical in both endpoints and stay COMMON, exactly as in
    canonical QresFEP.  Cost: the residue is a hybrid model (OPLS backbone, Sage
    side chain, mixed junction torsions), never a pure Sage residue.

``"openff"``
    Every atom of X, backbone included, gets OpenFF types and charges (taken from
    the capped model; the residual of the caps is redistributed over X so the
    residue is integral).  Terms crossing into the neighbours use OpenFF where the
    capped model contains all their atoms (cap C/O/CH3 stand for the previous
    residue's C/O/CA, cap N/H/CH3 for the next residue's N/H/CA) and fall back to
    the host term with X's backbone atoms replaced by their OPLS equivalents where
    it reaches further.  Consequence: the backbone of X differs from the backbone
    of an OPLS residue in charges, LJ and bonded terms, so in a mutation OPLS-WT ->
    X the backbone atoms are *not* COMMON: they must be perturbed (charge/LJ/bonded
    changes on the backbone, and on the neighbours' junction terms).

Global incompatibilities that neither mode removes (Q has one value per system):
OPLS-AA/M uses geometric LJ mixing and a 1-4 electrostatic scale of 0.5; Sage uses
Lorentz-Berthelot and 0.8333.  OpenFF LJ parameters are converted to Q's
geometric A/B form, so self-interactions are exact and cross-interactions use
geometric sigma; all 1-4 electrostatics inside X are scaled by 0.5.  Both choices
are recorded in the provenance.

Stereochemistry
---------------
Nothing in the library or parameter file encodes CA chirality: Sage's SMIRKS are
stereo-blind and the library has no chirality-restraining improper on CA.  An
L- and a D-residue therefore yield identical ``.lib``/``.prm`` up to the charges,
which differ only through the conformer used for AM1-BCC (and not at all with
NAGL, which is graph-based).  Chirality lives entirely in the coordinates; it is
recorded in the provenance (``ca_handedness``) from the embedded conformer.
"""

from __future__ import annotations

import datetime as _dt
import itertools
import json
import math
import os
import re
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from rdkit.Chem.MolStandardize import rdMolStandardize

from .provenance import _git_description

try:  # the package version, without importing the heavy QligFEP modules
    from . import __version__ as _QLIGFEP_VERSION
except ImportError:  # pragma: no cover
    _QLIGFEP_VERSION = "unknown"

#: Directory of the host force-field files (OPLSAAM.lib/.prm).
FF_DIR = Path(__file__).resolve().parent / "FF"

#: Default OpenFF force field. The constrained Sage file still carries X-H bond
#: parameters, which Q needs (SHAKE is a run-time choice in Q).
DEFAULT_FORCEFIELD = "openff-2.3.0.offxml"
DEFAULT_NAGL_MODEL = "openff-gnn-am1bcc-1.0.0.pt"

BACKBONE_NAMES = ("N", "H", "CA", "HA", "C", "O")
BACKBONE_MODES = {
    "opls": "host OPLS-AA/M types and charges on N/H/CA/HA/C/O; OpenFF side chain with "
    "uniform charge shift to an integral residue; backbone stays COMMON vs OPLS residues",
    "openff": "OpenFF types and charges on the whole residue (from the capped model, caps' "
    "residual redistributed over X); backbone is NOT common with OPLS residues",
}
#: Greek position letters used in PDB side-chain atom names.
GREEK = "BGDEZHTIK"
#: Q's type-name length (``keylength`` in src/q6/index.f90).
Q_KEYLENGTH = 8

#: Capped-model atoms that stand for atoms of the neighbouring residues:
#: (cap residue, cap atom name) -> (sign, neighbour backbone atom name).
CAP_ROLE = {
    ("ACE", "C"): ("-", "C"),
    ("ACE", "O"): ("-", "O"),
    ("ACE", "CH3"): ("-", "CA"),
    ("NMA", "N"): ("+", "N"),
    ("NMA", "H"): ("+", "H"),
    ("NMA", "CA"): ("+", "CA"),
}

_ELEMENT_MASS = {"H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999, "F": 18.998, "S": 32.06,
                 "P": 30.974, "Cl": 35.45, "Br": 79.904, "I": 126.90}

_FREE_AA = Chem.MolFromSmarts("[NX3;!$(N-C=O):1]-[CX4:2]-[CX3:3](=[OX1:4])-[OX2H1,OX1-]")
_CAPPED = Chem.MolFromSmarts("[CH3]-C(=O)-[NX3]-[CX4]-C(=O)-[NX3;H1]-[CH3]")
_CAP_REACTION = AllChem.ReactionFromSmarts(
    "[NX3;!$(N-C=O):1]-[CX4:2]-[CX3:3](=[OX1:4])-[OX2H1,OX1-]>>CC(=O)[N:1][C:2][C:3](=[O:4])NC"
)


def _uncharge(mol: Chem.Mol) -> Chem.Mol:
    """Neutralise (zwitterion -> neutral amino acid) without RDKit's per-call log line."""
    RDLogger.DisableLog("rdApp.info")
    try:
        return rdMolStandardize.Uncharger().uncharge(mol)
    finally:
        RDLogger.EnableLog("rdApp.info")


class NcaaError(Exception):
    """Raised when a residue cannot be built or parameterised."""


# ---------------------------------------------------------------------------
# Host force field (Q .lib/.prm) reading
# ---------------------------------------------------------------------------


@dataclass
class LibResidue:
    """A residue entry of a Q library file."""

    name: str
    atoms: list[tuple[str, str, float]]  # (name, type, charge)
    bonds: list[tuple[str, str]]
    impropers: list[tuple[str, str, str, str]]
    connections: dict[str, str]
    charge_groups: list[list[str]]

    @property
    def types(self) -> dict[str, str]:
        return {name: tac for name, tac, _ in self.atoms}

    @property
    def net_charge(self) -> float:
        return sum(q for *_, q in self.atoms)


def read_lib(path: os.PathLike | str) -> dict[str, LibResidue]:
    """Read every residue of a Q ``.lib`` file (atoms, bonds, impropers, connections)."""
    residues: dict[str, LibResidue] = {}
    current = None
    section = None
    for raw in Path(path).read_text().splitlines():
        if raw.startswith("*"):
            continue
        header = re.match(r"^\{([^}]+)\}", raw)
        if header:
            current = LibResidue(header.group(1), [], [], [], {}, [])
            residues[current.name] = current
            section = None
            continue
        if current is None:
            continue
        content = raw.split("!", 1)[0].strip()
        if not content:
            continue
        sec = re.match(r"^\[([^]]+)\]", content)
        if sec:
            section = sec.group(1).lower()
            continue
        parts = content.split()
        if section == "atoms" and len(parts) >= 4:
            current.atoms.append((parts[1], parts[2], float(parts[3])))
        elif section == "bonds" and len(parts) >= 2:
            current.bonds.append((parts[0], parts[1]))
        elif section == "impropers" and len(parts) >= 4:
            current.impropers.append(tuple(parts[:4]))
        elif section == "connections" and len(parts) >= 2:
            current.connections[parts[0].lower()] = parts[1]
        elif section == "charge_groups":
            current.charge_groups.append(parts)
    return residues


@dataclass
class PrmTables:
    """Bonded and LJ parameters of a Q ``.prm`` file, keyed by atom types."""

    atom_types: dict[str, list[float]] = field(default_factory=dict)
    bonds: dict[tuple, list[float]] = field(default_factory=dict)
    angles: dict[tuple, list[float]] = field(default_factory=dict)
    torsions: dict[tuple, list[list[float]]] = field(default_factory=lambda: defaultdict(list))
    impropers: dict[tuple, list[float]] = field(default_factory=dict)

    def merge(self, other: "PrmTables") -> "PrmTables":
        merged = PrmTables()
        for name in ("atom_types", "bonds", "angles", "impropers"):
            getattr(merged, name).update(getattr(self, name))
            getattr(merged, name).update(getattr(other, name))
        for table in (self.torsions, other.torsions):
            for key, terms in table.items():
                merged.torsions[key].extend(terms)
        return merged

    # Lookups follow Q's own rules (src/q6/prep.f90: bondcode/anglecode/torcode/impcode).
    def bond(self, ti, tj):
        return self.bonds.get((ti, tj)) or self.bonds.get((tj, ti))

    def angle(self, ti, tj, tk):
        return self.angles.get((ti, tj, tk)) or self.angles.get((tk, tj, ti))

    def torsion(self, ti, tj, tk, tl):
        """All terms Q would apply: exact match first, then the wildcard tiers of ``torcode``."""
        w = "?"
        tiers = [
            [(ti, tj, tk, tl), (tl, tk, tj, ti)],
            [(w, tj, tk, tl), (w, tk, tj, ti)],
            [(ti, tj, tk, w), (tl, tk, tj, w)],
            [(w, tj, tk, w), (w, tk, tj, w)],
            [(w, w, tk, tl), (w, w, tj, ti), (ti, tj, w, w), (tl, tk, w, w)],
        ]
        for tier in tiers:
            found = []
            for key in dict.fromkeys(tier):
                found.extend(self.torsions.get(key, []))
            if found:
                return found
        return None

    def improper(self, ti, tj, tk, tl):
        """Order-independent four-type match, as Q's ``impcode`` (wildcards last)."""
        want = sorted((ti, tj, tk, tl))
        for key, value in self.impropers.items():
            if sorted(key) == want:
                return value
        for key, value in self.impropers.items():
            concrete = [t for t in key if t != "?"]
            pool = [ti, tj, tk, tl]
            if len(concrete) < 4 and all(t in pool and not pool.remove(t) for t in concrete):
                return value
        return None


def read_prm(path: os.PathLike | str) -> PrmTables:
    """Parse a Q ``.prm`` file (or fragment) into :class:`PrmTables`."""
    tables = PrmTables()
    section = None
    for raw in Path(path).read_text().splitlines():
        content = raw.split("!", 1)[0].strip()
        if not content or content.startswith("*"):
            continue
        sec = re.match(r"^\[([^]]+)\]", content)
        if sec:
            section = sec.group(1).lower()
            continue
        parts = content.split()
        try:
            if section == "atom_types" and len(parts) >= 7:
                tables.atom_types[parts[0]] = [float(x) for x in parts[1:7]]
            elif section == "bonds" and len(parts) >= 4:
                tables.bonds[tuple(parts[:2])] = [float(x) for x in parts[2:4]]
            elif section == "angles" and len(parts) >= 5:
                tables.angles[tuple(parts[:3])] = [float(x) for x in parts[3:5]]
            elif section == "torsions" and len(parts) >= 8:
                tables.torsions[tuple(parts[:4])].append([float(x) for x in parts[4:8]])
            elif section == "impropers" and len(parts) >= 6:
                tables.impropers[tuple(parts[:4])] = [float(x) for x in parts[4:6]]
        except ValueError:
            continue
    return tables


# ---------------------------------------------------------------------------
# Capped model and atom naming
# ---------------------------------------------------------------------------


def cap_amino_acid(smiles: str) -> tuple[Chem.Mol, bool]:
    """Return the capped ``ACE-X-NME`` molecule (no explicit H) and whether capping was done.

    The input may be the free amino acid (neutral or zwitterionic) or the capped
    dipeptide.  CA stereo of the input is preserved.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise NcaaError(f"Unreadable SMILES: {smiles!r}")
    if mol.HasSubstructMatch(_CAPPED) and not mol.HasSubstructMatch(_FREE_AA):
        return mol, False
    mol = _uncharge(mol)  # zwitterion -> neutral form
    matches = mol.GetSubstructMatches(_FREE_AA)
    if len(matches) != 1:
        raise NcaaError(f"Expected exactly one alpha-amino-acid motif in {smiles!r}, found {len(matches)}")
    products = _CAP_REACTION.RunReactants((mol,))
    if not products:
        raise NcaaError(f"Capping failed for {smiles!r}")
    capped = products[0][0]
    Chem.SanitizeMol(capped)
    capped = Chem.MolFromSmiles(Chem.MolToSmiles(capped))  # clean property cache, keep stereo
    return capped, True


def _greek_names(mol: Chem.Mol, ca: int, backbone: set[int]) -> dict[int, str]:
    """PDB-style names (CB, CG1, CD2, OH, ...) for the heavy side-chain atoms of one residue."""
    depth = {ca: 0}
    parents: dict[int, list[int]] = defaultdict(list)
    frontier = [ca]
    while frontier:
        nxt = []
        for idx in frontier:
            for nb in mol.GetAtomWithIdx(idx).GetNeighbors():
                j = nb.GetIdx()
                if nb.GetAtomicNum() == 1 or j in backbone:
                    continue
                if j not in depth:
                    depth[j] = depth[idx] + 1
                    nxt.append(j)
                if depth[j] == depth[idx] + 1:
                    parents[j].append(idx)
        frontier = nxt

    def subtree(j, seen=None):
        seen = seen if seen is not None else set()
        seen.add(j)
        for nb in mol.GetAtomWithIdx(j).GetNeighbors():
            k = nb.GetIdx()
            if k in depth and depth.get(k, 0) > depth[j] and k not in seen:
                subtree(k, seen)
        return seen

    index: dict[int, str] = {ca: ""}
    names: dict[int, str] = {}
    by_depth = defaultdict(list)
    for j, d in depth.items():
        if d > 0:
            by_depth[d].append(j)
    for d in sorted(by_depth):
        if d > len(GREEK):
            raise NcaaError("Side chain too long for PDB greek naming")
        level = by_depth[d]
        # children of each parent, larger branch first, then heavier element
        children = defaultdict(list)
        for j in level:
            children[parents[j][0]].append(j)
        for p, kids in children.items():
            kids.sort(key=lambda j: (-len(subtree(j)), -mol.GetAtomWithIdx(j).GetAtomicNum(), j))
            for k, j in enumerate(kids, 1):
                if len(parents[j]) > 1:  # ring closure atom (Phe CZ): no branch index
                    index[j] = ""
                elif index[p]:
                    index[j] = index[p] if len(kids) == 1 else index[p] + str(k)
                elif len(kids) > 1:
                    index[j] = str(k)
                else:
                    index[j] = ""
        for j in level:
            atom = mol.GetAtomWithIdx(j)
            names[j] = atom.GetSymbol().upper() + GREEK[d - 1] + index[j]
    return names


def _hydrogen_names(heavy_name: str, n: int) -> list[str]:
    suffix = heavy_name[1:] if len(heavy_name) > 1 and heavy_name[0] in "CNOS" else heavy_name[2:]
    if n == 1:
        return ["H" + suffix]
    if n == 2:
        return [f"H{suffix}2", f"H{suffix}3"]
    return [f"H{suffix}{i}" for i in range(1, n + 1)]


@dataclass
class CappedModel:
    """``ACE-X-NMA`` with explicit hydrogens, one conformer, and per-atom residue/name labels."""

    mol: Chem.Mol
    residue: list[str]  # "ACE", "X", "NMA"
    names: list[str]
    input_smiles: str
    capped_by_builder: bool
    conformer_method: str

    def index(self, residue: str, name: str) -> int:
        for i, (r, n) in enumerate(zip(self.residue, self.names)):
            if r == residue and n == name:
                return i
        raise KeyError((residue, name))

    @property
    def x_atoms(self) -> list[int]:
        return [i for i, r in enumerate(self.residue) if r == "X"]

    def ca_handedness(self) -> str:
        """``"L"`` or ``"D"`` from the conformer (signed volume of N, C, CB around CA)."""
        pos = self.mol.GetConformer().GetPositions()
        ca, n, c = (self.index("X", a) for a in ("CA", "N", "C"))
        try:
            cb = self.index("X", "CB")
        except KeyError:
            return "achiral"
        v = np.dot(np.cross(pos[n] - pos[ca], pos[c] - pos[ca]), pos[cb] - pos[ca])
        return "L" if v > 0 else "D"


def build_capped_model(smiles: str, rename: Optional[dict[str, str]] = None, seed: int = 0xC0FFEE) -> CappedModel:
    """Cap, protonate, name and embed the residue."""
    capped, did_cap = cap_amino_acid(smiles)
    mol = Chem.AddHs(capped)
    matches = mol.GetSubstructMatches(_CAPPED)
    if not matches:
        raise NcaaError("No ACE-X-NME backbone found")
    ace_ch3, ace_c, ace_o, n, ca, c, o, nme_n, nme_ch3 = matches[0]

    residue = ["X"] * mol.GetNumAtoms()
    names = [""] * mol.GetNumAtoms()

    def hs(i):
        return [nb.GetIdx() for nb in mol.GetAtomWithIdx(i).GetNeighbors() if nb.GetAtomicNum() == 1]

    for idx, nm in ((ace_c, "C"), (ace_o, "O"), (ace_ch3, "CH3")):
        residue[idx], names[idx] = "ACE", nm
    for k, h in enumerate(hs(ace_ch3), 1):
        residue[h], names[h] = "ACE", f"HH3{k}"
    for idx, nm in ((nme_n, "N"), (nme_ch3, "CA")):
        residue[idx], names[idx] = "NMA", nm
    for h in hs(nme_n):
        residue[h], names[h] = "NMA", "H"
    for k, h in enumerate(hs(nme_ch3), 1):
        residue[h], names[h] = "NMA", f"HA{k}"

    names[n], names[ca], names[c], names[o] = "N", "CA", "C", "O"
    n_h = hs(n)
    if len(n_h) > 1:
        raise NcaaError("Backbone N carries more than one hydrogen")
    if n_h:
        names[n_h[0]] = "H"
    ca_h = hs(ca)
    for h, nm in zip(ca_h, ["HA"] if len(ca_h) == 1 else ["HA2", "HA3"]):
        names[h] = nm

    heavy = _greek_names(mol, ca, {n, c, ace_c, nme_n})
    for j, nm in heavy.items():
        names[j] = nm
        for h, hn in zip(hs(j), _hydrogen_names(nm, len(hs(j)))):
            names[h] = hn
    if rename:
        for i, nm in enumerate(names):
            if residue[i] == "X" and nm in rename:
                names[i] = rename[nm]
                for h, hn in zip(hs(i), _hydrogen_names(rename[nm], len(hs(i)))):
                    names[h] = hn

    x_names = [nm for r, nm in zip(residue, names) if r == "X"]
    if "" in x_names or len(set(x_names)) != len(x_names):
        raise NcaaError(f"Atom naming failed or is ambiguous: {x_names}")
    if any(len(nm) > 4 for nm in x_names):
        raise NcaaError(f"Atom names longer than 4 characters: {x_names}")

    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    if AllChem.EmbedMolecule(mol, params) != 0:
        raise NcaaError("Conformer embedding failed")
    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    Chem.AssignStereochemistryFrom3D(mol)
    return CappedModel(
        mol, residue, names, smiles, did_cap,
        f"RDKit ETKDGv3 (randomSeed={seed}) + MMFF94 minimisation (maxIters=2000)",
    )


# ---------------------------------------------------------------------------
# OpenFF charges and parameters
# ---------------------------------------------------------------------------


_VERSIONED = ("openff-toolkit", "openff-forcefields", "openff-interchange", "openff-nagl",
              "openff-nagl-models", "openff-units", "rdkit", "ambertools", "numpy", "python")


def _toolkit_versions() -> dict[str, str]:
    """Versions of the packages that determine the parameters (conda metadata first, then pip)."""
    import importlib.metadata as md
    import sys

    versions = {}
    meta = Path(sys.prefix) / "conda-meta"
    if meta.is_dir():
        for f in meta.glob("*.json"):
            m = re.match(r"^(.*)-([^-]+)-([^-]+)\.json$", f.name)
            if m and m.group(1) in _VERSIONED:
                versions[m.group(1)] = m.group(2)
    for pkg in _VERSIONED:
        if pkg not in versions:
            try:
                versions[pkg] = md.version(pkg)
            except md.PackageNotFoundError:
                pass
    versions["rdkit_runtime"] = Chem.rdBase.rdkitVersion
    return dict(sorted(versions.items()))


def _assign_charges(offmol, method: str, nagl_model: str) -> tuple[np.ndarray, str]:
    from openff.units import unit

    if method == "am1bcc":
        from openff.toolkit.utils.toolkits import AmberToolsToolkitWrapper

        AmberToolsToolkitWrapper().assign_partial_charges(
            offmol, partial_charge_method="am1bcc", use_conformers=offmol.conformers
        )
        label = "AM1-BCC (AmberTools sqm via OpenFF toolkit; single supplied conformer, sqm-optimised)"
    elif method == "nagl":
        from openff.toolkit.utils.nagl_wrapper import NAGLToolkitWrapper

        NAGLToolkitWrapper().assign_partial_charges(offmol, partial_charge_method=nagl_model)
        label = f"NAGL graph model {nagl_model} (AM1-BCC surrogate; conformer-independent)"
    else:
        raise NcaaError(f"Unknown charge method {method!r}; use 'am1bcc' or 'nagl'")
    return np.array(offmol.partial_charges.m_as(unit.elementary_charge), dtype=float), label


def _q(quantity, units: str) -> float:
    from openff.units import unit

    return float(quantity.m_as(unit(units)))


# ---------------------------------------------------------------------------
# The residue parameter set
# ---------------------------------------------------------------------------


@dataclass
class Term:
    """One bonded term of the endpoint, by residue-local atom names (``-C``/``+N`` = neighbours)."""

    kind: str  # bond | angle | torsion | improper
    atoms: tuple[str, ...]
    types: tuple[str, ...]
    params: list  # Q units: bond [K, r0], angle [K, th0], torsion [[K, n, phase, paths],...], improper [K, phi0]
    source: str  # "openff:<smirks id>", "host:<file>"


@dataclass
class ResidueParameters:
    code: str
    description: str
    backbone_mode: str
    atoms: list[dict]  # name, element, type, charge, sigma, epsilon, mass, source
    bonds: list[tuple[str, str]]
    lib_impropers: list[tuple[str, str, str, str]]
    charge_groups: list[list[str]]
    terms: list[Term]  # terms whose parameters the fragment .prm defines (new types only)
    host_terms: list[Term]  # internal X terms resolved by the host .prm (opls backbone)
    net_charge: int
    provenance: dict
    capped: CappedModel

    # ----------------------------------------------------------------- writers
    def lib_text(self) -> str:
        lines = [_star_header(self, "library entry")]
        lines.append(f"{{{self.code}}} !            charge {self.net_charge:4.1f}   ! {self.description}")
        lines.append("    [atoms]")
        for i, a in enumerate(self.atoms, 1):
            lines.append(f"        {i:<5d} {a['name']:<5} {a['type']:<9}{a['charge']:>8.4f}")
        lines.append("    [bonds]")
        lines += [f"        {i:<5} {j:<5}" for i, j in self.bonds]
        lines.append("    [connections]")
        lines.append("        head  N")
        lines.append("        tail  C")
        lines.append("    [impropers]")
        lines += ["        " + "".join(f"{a:<6}" for a in imp) for imp in self.lib_impropers]
        lines.append("    [charge_groups]")
        lines += ["        " + "".join(f"{a:<6}" for a in grp) for grp in self.charge_groups]
        lines.append("*" + "-" * 95)
        return "\n".join(lines) + "\n"

    def prm_text(self) -> str:
        out = [_star_header(self, "parameter fragment (append section-wise to OPLSAAM.prm)")]
        out.append("[atom_types]")
        out.append(f"! {self.code} vdW parameters (geometric A/B form of the OpenFF sigma/epsilon)")
        for a in self.atoms:
            if not a["type"].startswith(self.code):
                continue
            A = math.sqrt(4 * a["epsilon"] * a["sigma"] ** 12)
            B = math.sqrt(4 * a["epsilon"] * a["sigma"] ** 6)
            out.append(
                f"{a['type']:<8}{A:>11.4f}{A:>11.4f}{B:>10.4f}{A / math.sqrt(2):>11.4f}"
                f"{B / math.sqrt(2):>9.4f}{a['mass']:>9.4f}  1 ! {a['source']}"
            )
        sections = {"bond": "[bonds]", "angle": "[angles]", "torsion": "[torsions]", "improper": "[impropers]"}
        for kind, header in sections.items():
            out.append(header)
            out.append(f"! {self.code} {kind} parameters")
            seen = set()
            for t in self.terms:
                if t.kind != kind:
                    continue
                key = _canonical_key(kind, t.types)
                if key in seen:
                    continue
                seen.add(key)
                ty = "".join(f"{x:<9}" for x in t.types)
                if kind in ("bond", "angle"):
                    out.append(f"{ty}{t.params[0]:>10.3f}{t.params[1]:>10.4f}   ! {t.source}")
                elif kind == "improper":
                    out.append(f"{ty}{t.params[0]:>10.4f}{t.params[1]:>10.3f}   ! {t.source}")
                else:
                    # Q applies every exact-match line (prep.f90 torcode), so multi-term
                    # torsions are plain repeated lines; periodicities stay positive.
                    for fk, n, phase, paths in t.params:
                        out.append(f"{ty}{fk:>10.5f}{abs(n):>6.1f}{phase:>10.3f}{paths:>5.1f}   ! {t.source}")
        return "\n".join(out) + "\n"

    def endpoint_state(self) -> dict:
        """Residue-local ChemicalState: what a generic AtomMapping/topology-diff engine consumes."""
        return {
            "schema": "qresfepx.endpoint_state/0.1",
            "residue": self.code,
            "backbone_mode": self.backbone_mode,
            "net_charge": self.net_charge,
            "lj_convention": "sigma (Angstrom), epsilon (kcal/mol); host combination rule geometric",
            "atoms": self.atoms,
            "bonds": [list(b) for b in self.bonds],
            "terms": [
                {"kind": t.kind, "atoms": list(t.atoms), "types": list(t.types), "params": t.params,
                 "source": t.source}
                for t in self.terms + self.host_terms
            ],
            "param_units": {
                "bond": "[K kcal/mol/A^2, r0 A], E = 0.5 K (r - r0)^2",
                "angle": "[K kcal/mol/rad^2, theta0 deg], E = 0.5 K (theta - theta0)^2",
                "torsion": "[[K kcal/mol, n, phase deg, paths]], E = sum K/paths (1 + cos(n phi - phase))",
                "improper": "[K kcal/mol, phi0 deg], E = K (1 + cos(2 phi - phi0)), periodic",
            },
        }

    def write(self, out_dir: os.PathLike | str) -> dict[str, Path]:
        out = Path(out_dir)
        out.mkdir(parents=True, exist_ok=True)
        paths = {
            "lib": out / f"{self.code}.lib",
            "prm": out / f"{self.code}.prm",
            "provenance": out / f"{self.code}.provenance.json",
            "endpoint": out / f"{self.code}.endpoint.json",
            "capped_pdb": out / f"{self.code}_capped.pdb",
        }
        paths["lib"].write_text(self.lib_text())
        paths["prm"].write_text(self.prm_text())
        paths["provenance"].write_text(json.dumps(self.provenance, indent=2) + "\n")
        paths["endpoint"].write_text(json.dumps(self.endpoint_state(), indent=1) + "\n")
        paths["capped_pdb"].write_text(capped_pdb(self.capped, self.code))
        return paths


def _star_header(res: ResidueParameters, what: str) -> str:
    p = res.provenance
    lines = [
        "*---- QresFEP-X ncAA endpoint " + "-" * 66,
        f"* {res.code} {what}",
        f"* generator : QligFEP.ncaa_params (QligFEP {p['qligfep_version']}, git {p['git_commit']})",
        f"* force fld : {p['openff_forcefield']} on host {p['host_forcefield']}; backbone mode '{res.backbone_mode}'",
        f"* charges   : {p['charge_method']}",
        f"* date      : {p['date']}   (full record: {res.code}.provenance.json)",
        "*" + "-" * 95,
    ]
    return "\n".join(lines)


def _canonical_key(kind: str, types: tuple) -> tuple:
    if kind == "improper":
        return tuple(sorted(types))
    return min(tuple(types), tuple(reversed(types)))


def capped_pdb(model: CappedModel, code: str) -> str:
    """PDB of ACE-X-NMA with OPLS cap names (residues 1-3)."""
    pos = model.mol.GetConformer().GetPositions()
    order = {"ACE": 0, "X": 1, "NMA": 2}
    lines = []
    serial = 0
    for res in ("ACE", "X", "NMA"):
        for i in [i for i, r in enumerate(model.residue) if r == res]:
            serial += 1
            name = model.names[i]
            el = model.mol.GetAtomWithIdx(i).GetSymbol()
            pdbname = f" {name:<3}" if len(name) < 4 else name
            resname = code if res == "X" else res
            x, y, z = pos[i]
            lines.append(
                f"ATOM  {serial:5d} {pdbname:<4} {resname:<3}  {order[res] + 1:4d}    "
                f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {el:>2}"
            )
    # no TER/END: qprep reads TER as a GAP line and then finds no molecule
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------
# Builder
# ---------------------------------------------------------------------------


def _round_fixed_sum(charges: dict[int, float], fixed: dict[int, float], target: int, decimals: int = 4):
    """Round ``charges`` (free atoms) so that ``sum(free) + sum(fixed) == target`` exactly."""
    scale = 10**decimals
    fixed_units = sum(int(round(q * scale)) for q in fixed.values())
    want = target * scale - fixed_units
    idx = list(charges)
    raw = np.array([charges[i] * scale for i in idx])
    floor = np.floor(raw).astype(int)
    add = want - int(floor.sum())
    if not 0 <= add <= len(idx):
        raise NcaaError("Charge rounding cannot reach the integral target; charges were not corrected")
    order = np.argsort(-(raw - floor), kind="stable")
    floor[order[:add]] += 1
    return {i: int(u) / scale for i, u in zip(idx, floor)}


def build_residue(
    code: str,
    smiles: str,
    description: str = "",
    backbone: str = "opls",
    charge_method: str = "auto",
    forcefield: str = DEFAULT_FORCEFIELD,
    nagl_model: Optional[str] = None,
    host_forcefield: os.PathLike | str = FF_DIR / "OPLSAAM",
    rename: Optional[dict[str, str]] = None,
    seed: int = 0xC0FFEE,
) -> ResidueParameters:
    """Parameterise noncanonical residue ``code`` from ``smiles``; see the module docstring."""
    from openff.toolkit import ForceField, Molecule

    code = code.upper()
    if not re.fullmatch(r"[A-Z0-9]{3}", code):
        raise NcaaError("Residue code must be three characters (A-Z, 0-9)")
    if backbone not in BACKBONE_MODES:
        raise NcaaError(f"backbone must be one of {list(BACKBONE_MODES)}")
    host_forcefield = Path(host_forcefield)
    host_lib = read_lib(host_forcefield.with_suffix(".lib"))
    host_prm = read_prm(host_forcefield.with_suffix(".prm"))
    if code in host_lib:
        raise NcaaError(f"{code} already exists in {host_forcefield.name}.lib")

    model = build_capped_model(smiles, rename=rename, seed=seed)
    mol = model.mol
    offmol = Molecule.from_rdkit(mol, allow_undefined_stereo=True, hydrogens_are_explicit=True)
    ff = ForceField(forcefield)
    # "auto" follows the force field's own charge model: Sage 2.3 names a NAGL
    # model (<NAGLCharges>), earlier Sage releases ToolkitAM1BCC.
    ff_nagl = ff.get_parameter_handler("NAGLCharges").model_file if "NAGLCharges" in ff.registered_parameter_handlers else None
    if charge_method == "auto":
        charge_method = "nagl" if ff_nagl else "am1bcc"
    nagl_model = nagl_model or ff_nagl or DEFAULT_NAGL_MODEL
    raw_charges, charge_label = _assign_charges(offmol, charge_method, nagl_model)
    labels = ff.label_molecules(offmol.to_topology())[0]
    net = int(round(sum(a.GetFormalCharge() for a in mol.GetAtoms())))

    has_nh = any(model.residue[i] == "X" and model.names[i] == "H" for i in range(mol.GetNumAtoms()))
    template = host_lib["ALA" if has_nh else "PRO"]
    host_bb = {n: (t, q) for n, t, q in template.atoms if n in BACKBONE_NAMES}

    x_idx = _lib_order(model)
    name_of = {i: model.names[i] for i in x_idx}
    is_bb = {i: name_of[i] in BACKBONE_NAMES for i in x_idx}
    use_host = {i: backbone == "opls" and is_bb[i] for i in x_idx}

    # --- types
    types: dict[int, str] = {}
    for i in x_idx:
        types[i] = host_bb[name_of[i]][0] if use_host[i] else f"{code}{name_of[i]}"
        if len(types[i]) > Q_KEYLENGTH:
            raise NcaaError(f"Type name {types[i]} exceeds Q's {Q_KEYLENGTH} characters")
    # Cap atoms stand in for neighbour atoms; one representative host type each
    # (ALA neighbours).  Other neighbour types are enumerated in _junction_terms.
    ala = host_lib["ALA"].types
    for i, (r, n) in enumerate(zip(model.residue, model.names)):
        if (r, n) in CAP_ROLE:
            types[i] = ala[CAP_ROLE[(r, n)][1]]

    # --- charges
    x_sum = float(raw_charges[x_idx].sum())
    if backbone == "opls":
        fixed = {i: host_bb[name_of[i]][1] for i in x_idx if use_host[i]}
        free = [i for i in x_idx if not use_host[i]]
        if not free:
            raise NcaaError("Residue has no side chain; 'opls' mode would just reproduce the host residue")
        shift = (net - sum(fixed.values()) - float(raw_charges[free].sum())) / len(free)
        corrected = {i: float(raw_charges[i]) + shift for i in free}
        correction = {"scheme": "OPLS backbone charges fixed; uniform shift of all side-chain atoms",
                      "shift_per_atom_e": shift, "n_shifted": len(free),
                      "total_shift_e": shift * len(free)}
    else:
        fixed = {}
        shift = (net - x_sum) / len(x_idx)
        corrected = {i: float(raw_charges[i]) + shift for i in x_idx}
        correction = {"scheme": "caps discarded; residual (net - sum over X) spread uniformly over X",
                      "shift_per_atom_e": shift, "n_shifted": len(x_idx), "total_shift_e": shift * len(x_idx),
                      "cap_charge_sum_e": float(raw_charges.sum() - x_sum)}
    rounded = _round_fixed_sum(corrected, fixed, net)
    rounded.update(fixed)

    # --- atoms
    vdw = labels["vdW"]
    atoms = []
    for i in x_idx:
        p = vdw[(i,)]
        el = mol.GetAtomWithIdx(i).GetSymbol()
        if use_host[i]:
            src = f"host:{host_forcefield.name} {template.name} {name_of[i]}"
            sigma = eps = float("nan")
            Avdw = host_prm.atom_types.get(types[i])
            if Avdw:
                A, B = Avdw[0], Avdw[2]
                sigma = (A / B) ** (1 / 3) if B else 0.0
                eps = B**2 / (4 * sigma**6) if sigma else 0.0
        else:
            src = f"openff:{p.id}"
            sigma = _q(p.sigma, "angstrom") if p.sigma is not None else _q(p.rmin_half, "angstrom") * 2 / 2 ** (1 / 6)
            eps = _q(p.epsilon, "kilocalorie / mole")
        atoms.append({
            "name": name_of[i], "element": el, "type": types[i], "charge": rounded[i],
            "openff_charge_raw": float(raw_charges[i]), "sigma": sigma, "epsilon": eps,
            "mass": _ELEMENT_MASS.get(el, mol.GetAtomWithIdx(i).GetMass()), "source": src,
        })
    order = {i: k for k, i in enumerate(x_idx)}

    # --- lib bonds
    bonds = []
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in order and j in order:
            bonds.append((name_of[i], name_of[j]))

    # --- bonded terms from OpenFF (internal to the capped model)
    def local_name(i):
        if model.residue[i] == "X":
            return name_of[i]
        role = CAP_ROLE.get((model.residue[i], model.names[i]))
        return None if role is None else role[0] + role[1]

    terms: list[Term] = []
    host_terms: list[Term] = []
    kinds = {"Bonds": "bond", "Angles": "angle", "ProperTorsions": "torsion"}
    for section, kind in kinds.items():
        for idx, p in labels[section].items():
            if not any(i in order for i in idx):
                continue
            locs = tuple(local_name(i) for i in idx)
            if None in locs:  # reaches past the cap's neighbour stand-ins: handled by the host
                continue
            typ = tuple(types[i] for i in idx)
            if backbone == "opls" and all(i not in order or use_host[i] for i in idx):
                host_terms.append(Term(kind, locs, typ, [], "host"))
                continue
            terms.append(Term(kind, locs, typ, _openff_params(kind, p), f"openff:{p.id}"))

    # impropers: OpenFF trefoils centred on X atoms; 3 permutations at k/idivf (idivf auto = 3)
    lib_impropers = []
    for idx, p in labels["ImproperTorsions"].items():
        i, c, j, k = idx
        if c not in order:
            continue
        if backbone == "opls" and use_host[c]:
            continue  # backbone N/C impropers come from the host library convention
        if len(p.k) != 1 or int(p.periodicity[0]) != 2:
            raise NcaaError(f"Improper {p.id} is not a single n=2 term; Q's periodic impropers cannot hold it")
        idivf = float(p.idivf[0]) if p.idivf else 3.0
        fk = _q(p.k[0], "kilocalorie / mole") / idivf
        phase = _q(p.phase[0], "degree")
        for perm in ((i, c, j, k), (j, c, k, i), (k, c, i, j)):
            locs = tuple(local_name(a) for a in perm)
            if None in locs:
                raise NcaaError(f"Improper {p.id} reaches beyond the capped model")
            lib_impropers.append(locs)
            terms.append(Term("improper", locs, tuple(types[a] for a in perm), [fk, phase], f"openff:{p.id}"))
    if backbone == "opls":
        for imp in template.impropers:
            if imp[1] in ("N", "C"):
                lib_impropers.insert(0, imp)

    # --- junction terms with every host neighbour type; host fallbacks for openff mode
    terms += _junction_terms(code, backbone, terms, types, name_of, bonds, host_lib, host_prm, host_forcefield.name)

    # --- charge groups
    if backbone == "opls":
        bb_first = [n for n in ("N", "H", "CA", "HA") if n in name_of.values()]
        groups = [bb_first, [n for n in name_of.values() if n not in BACKBONE_NAMES], ["C", "O"]]
    else:
        groups = [[name_of[i] for i in x_idx]]

    prov = {
        "residue": code,
        "description": description,
        "input_smiles": smiles,
        "capped_smiles": Chem.MolToSmiles(Chem.RemoveHs(mol)),
        "capped_model": "ACE-X-NME built by QligFEP.ncaa_params" if model.capped_by_builder else "supplied capped",
        "ca_handedness": model.ca_handedness(),
        "ca_cip": _ca_cip(model),
        "net_charge": net,
        "backbone_mode": backbone,
        "backbone_mode_meaning": BACKBONE_MODES[backbone],
        "backbone_template": template.name if backbone == "opls" else None,
        "openff_forcefield": forcefield,
        "host_forcefield": host_forcefield.name,
        "host_files": [str(host_forcefield.with_suffix(s).name) for s in (".lib", ".prm")],
        "charge_method": charge_label,
        "charge_correction": correction,
        "charge_rounding": "4 decimals, largest-remainder, integral residue",
        "conformer": {
            "method": model.conformer_method,
            "coordinates_angstrom": {
                f"{model.residue[i]}:{model.names[i]}": [round(float(x), 4) for x in xyz]
                for i, xyz in enumerate(mol.GetConformer().GetPositions())
            },
        },
        "lj_conversion": "OpenFF sigma/epsilon -> Q geometric A=sqrt(4 eps sigma^12), B=sqrt(4 eps sigma^6); "
        "1-4 A/sqrt2, B/sqrt2 (= 0.5 LJ 1-4, as Sage); cross terms use geometric sigma (Sage: arithmetic)",
        "electrostatic_14": "host scale_14 0.5 applies inside X (Sage: 0.8333)",
        "fitted_terms": [],
        "fitted_terms_note": "none: every OpenFF term is transferred from the force field as labelled; "
        "no QC torsion scans or refits were performed",
        "toolkit_versions": _toolkit_versions(),
        "qligfep_version": _QLIGFEP_VERSION,
        "git_commit": _git_description() or "unknown",
        "date": _dt.datetime.now(tz=_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    }
    return ResidueParameters(code, description or code, backbone, atoms, bonds, lib_impropers, groups, terms,
                             host_terms, net, prov, model)


def _lib_order(model: CappedModel) -> list[int]:
    """X atoms in canonical-residue order: N H CA HA, side chain (each heavy atom then its H), C O."""
    mol = model.mol
    by_name = {model.names[i]: i for i in model.x_atoms}
    first = [by_name[n] for n in ("N", "H", "CA", "HA", "HA2", "HA3") if n in by_name]
    last = [by_name["C"], by_name["O"]]
    done = set(first) | set(last)
    side = []
    queue = [by_name["CA"]]
    while queue:
        nxt = []
        for i in queue:
            heavy = sorted((nb.GetIdx() for nb in mol.GetAtomWithIdx(i).GetNeighbors()
                            if nb.GetAtomicNum() > 1 and nb.GetIdx() not in done and model.residue[nb.GetIdx()] == "X"),
                           key=lambda j: model.names[j])
            for j in heavy:
                done.add(j)
                side.append(j)
                hs = sorted((nb.GetIdx() for nb in mol.GetAtomWithIdx(j).GetNeighbors() if nb.GetAtomicNum() == 1),
                            key=lambda h: model.names[h])
                side += hs
                done.update(hs)
                nxt.append(j)
        queue = nxt
    order = first + side + last
    if sorted(order) != sorted(model.x_atoms):
        raise NcaaError("Library atom ordering lost atoms")
    return order


def _ca_cip(model: CappedModel) -> str:
    ca = model.index("X", "CA")
    atom = model.mol.GetAtomWithIdx(ca)
    return atom.GetProp("_CIPCode") if atom.HasProp("_CIPCode") else "none"


def _openff_params(kind: str, p) -> list:
    if kind == "bond":
        return [_q(p.k, "kilocalorie / mole / angstrom**2"), _q(p.length, "angstrom")]
    if kind == "angle":
        return [_q(p.k, "kilocalorie / mole / radian**2"), _q(p.angle, "degree")]
    out = []
    for n in range(len(p.k)):
        idivf = float(p.idivf[n]) if p.idivf else 1.0
        out.append([_q(p.k[n], "kilocalorie / mole"), float(p.periodicity[n]), _q(p.phase[n], "degree"), idivf])
    return out


def _graph_terms(edges: list[tuple]) -> dict[str, list[tuple]]:
    """Bonds, angles and proper torsions of an undirected graph (each listed once)."""
    adj = defaultdict(set)
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    bonds = {tuple(sorted(e)) for e in edges}
    angles = set()
    for j in adj:
        for i, k in itertools.combinations(sorted(adj[j]), 2):
            angles.add((i, j, k))
    torsions = set()
    for j, k in bonds:
        for i in adj[j] - {k}:
            for l in adj[k] - {j}:
                if i != l:
                    t = (i, j, k, l)
                    torsions.add(min(t, t[::-1]))
    return {"bond": sorted(bonds), "angle": sorted(angles), "torsion": sorted(torsions)}


def _junction_terms(code, backbone, terms, types, name_of, bonds, host_lib, host_prm, host_name) -> list[Term]:
    """Bonded terms between X and every possible host neighbour residue, by type.

    For each canonical neighbour of the host library (any residue with head and
    tail), the terms joining it to X are enumerated on the bond graph.  A term
    whose atoms all exist in the capped model gets the OpenFF parameters of that
    capped-model term, re-typed with the neighbour's host types (the cap atoms
    stand in for the neighbour's C/O/CA and N/H/CA).  A term reaching further into
    the neighbour gets -- only in ``openff`` mode -- the host parameters of the same
    term with X's backbone types replaced by their host equivalents (N238, C224,
    ...).  Terms made only of host types are left to the host ``.prm``.
    """
    x_type = {name_of[i]: types[i] for i in name_of}
    template = host_lib["ALA" if "H" in x_type else "PRO"]
    host_equiv = {n: t for n, t, _ in template.atoms if n in BACKBONE_NAMES}
    by_local = {}
    for t in terms:
        by_local[(t.kind, t.atoms)] = t
        by_local[(t.kind, tuple(reversed(t.atoms)))] = t

    def is_new(tac):
        return tac.startswith(code)

    out: list[Term] = []
    # every host residue that can precede X (has a tail: canonical, N-terminal, ACE) or
    # follow it (has a head: canonical, C-terminal, NMA)
    pairs = [(nb, sign) for nb in host_lib.values() for sign, conn in (("-", "tail"), ("+", "head"))
             if conn in nb.connections]
    for nb, sign in pairs:
        if True:
            nb_type = nb.types
            edges = [(("X", a), ("X", b)) for a, b in bonds]
            edges += [((sign, a), (sign, b)) for a, b in nb.bonds if a in nb_type and b in nb_type]
            if sign == "-":
                edges.append((("-", nb.connections["tail"]), ("X", "N")))
            else:
                edges.append((("X", "C"), ("+", nb.connections["head"])))
            graph = _graph_terms(edges)
            # impropers defined by the neighbour that reach into X
            nb_imps = []
            other = "+" if sign == "-" else "-"
            for imp in nb.impropers:
                if any(a.startswith(other) for a in imp):
                    nb_imps.append(tuple(("X", a[1:]) if a.startswith(other) else
                                         (sign, a) if not a[0] in "+-" else None for a in imp))
            for kind, items in list(graph.items()) + [("improper", [i for i in nb_imps if None not in i])]:
                for nodes in items:
                    if not any(r == "X" for r, _ in nodes) or not any(r == sign for r, _ in nodes):
                        continue
                    if any(r == sign and n not in nb_type for r, n in nodes):
                        continue
                    locs = tuple(n if r == "X" else r + n for r, n in nodes)
                    typ = tuple(x_type[n] if r == "X" else nb_type[n] for r, n in nodes)
                    if not any(is_new(t) for t in typ):
                        continue
                    src = by_local.get((kind, locs)) if kind != "improper" else None
                    if src is not None:
                        out.append(Term(kind, locs, typ, src.params, src.source))
                        continue
                    if backbone != "openff":
                        raise NcaaError(f"No parameters for junction {kind} {locs} {typ}")
                    equiv = tuple(host_equiv[n] if r == "X" and n in host_equiv else t
                                  for (r, n), t in zip(nodes, typ))
                    if any(is_new(t) for t in equiv):
                        raise NcaaError(f"Junction {kind} {locs} involves side-chain atoms beyond the capped model")
                    params = {"bond": host_prm.bond, "angle": host_prm.angle, "torsion": host_prm.torsion,
                              "improper": host_prm.improper}[kind](*equiv)
                    if params is None:
                        raise NcaaError(f"Host {host_name} has no {kind} for {equiv}")
                    if kind == "torsion":
                        params = [list(p) for p in params]
                    out.append(Term(kind, locs, typ, list(params), f"host:{host_name} {'-'.join(equiv)}"))
            # X's own OpenFF terms that name neighbour atoms, re-typed for this neighbour
            for t in terms:
                if not any(a.startswith(sign) for a in t.atoms):
                    continue
                if any(a[0] in "+-" and a[0] != sign for a in t.atoms):
                    continue
                if any(a.startswith(sign) and a[1:] not in nb_type for a in t.atoms):
                    continue
                typ = tuple(nb_type[a[1:]] if a.startswith(sign) else x_type[a] for a in t.atoms)
                out.append(Term(t.kind, t.atoms, typ, t.params, t.source))
    # keep one entry per type key; refuse conflicting parameters for the same key
    unique: dict[tuple, Term] = {}
    for t in out:
        key = (t.kind, _canonical_key(t.kind, t.types))
        if key in unique and unique[key].params != t.params:
            first = unique[key]
            raise NcaaError(f"Conflicting {t.kind} parameters for types {t.types}: {first.source} vs {t.source}")
        unique.setdefault(key, t)
    known = {(t.kind, _canonical_key(t.kind, t.types)) for t in terms}
    return [t for k, t in unique.items() if k not in known]


# ---------------------------------------------------------------------------
# Test peptides and qprep check
# ---------------------------------------------------------------------------

#: Free amino-acid SMILES of the host residues used as neighbours in test peptides.
CANONICAL_SMILES = {
    "ALA": "C[C@H](N)C(=O)O",
    "GLY": "NCC(=O)O",
    "PRO": "OC(=O)[C@@H]1CCCN1",
    "SER": "OC[C@H](N)C(=O)O",
}


def build_peptide(sequence: list[tuple[str, str]], rename: Optional[dict[str, dict]] = None,
                  seed: int = 0xC0FFEE) -> tuple[Chem.Mol, list[tuple[int, str, str]]]:
    """Build ``ACE-<residues>-NMA`` from free amino-acid SMILES and name it like the Q libraries.

    Args:
        sequence: ``[(residue name, free amino-acid SMILES), ...]``, N- to C-terminus.
        rename: optional per-residue-name atom renames (as in :func:`build_residue`).

    Returns:
        The embedded molecule and, per atom, ``(residue number, residue name, atom name)``.
    """
    rw = Chem.RWMol()
    info = []  # per residue: dict of backbone atom indices in rw
    for resname, smi in sequence:
        mol = _uncharge(Chem.MolFromSmiles(smi))
        match = mol.GetSubstructMatch(_FREE_AA)
        if not match:
            raise NcaaError(f"{resname}: no free amino-acid motif in {smi}")
        n, ca, c, o = match[:4]
        oh = [a.GetIdx() for a in mol.GetAtomWithIdx(c).GetNeighbors() if a.GetIdx() != o and a.GetAtomicNum() == 8][0]
        offset = rw.GetNumAtoms()
        rw.InsertMol(mol)
        info.append({"name": resname, "N": n + offset, "CA": ca + offset, "C": c + offset, "OH": oh + offset,
                     "atoms": set(range(offset, offset + mol.GetNumAtoms()))})
    ace_c = rw.AddAtom(Chem.Atom(6)); ace_o = rw.AddAtom(Chem.Atom(8)); ace_ch3 = rw.AddAtom(Chem.Atom(6))
    rw.AddBond(ace_c, ace_o, Chem.BondType.DOUBLE); rw.AddBond(ace_c, ace_ch3, Chem.BondType.SINGLE)
    rw.AddBond(ace_c, info[0]["N"], Chem.BondType.SINGLE)
    nme_n = rw.AddAtom(Chem.Atom(7)); nme_c = rw.AddAtom(Chem.Atom(6))
    rw.AddBond(nme_n, nme_c, Chem.BondType.SINGLE)
    rw.AddBond(info[-1]["C"], nme_n, Chem.BondType.SINGLE)
    for a, b in zip(info, info[1:]):
        rw.AddBond(a["C"], b["N"], Chem.BondType.SINGLE)
    for k, r in enumerate(info):
        rw.GetAtomWithIdx(r["OH"]).SetIntProp("drop", 1)
    for atom in rw.GetAtoms():
        atom.SetIntProp("orig", atom.GetIdx())
        atom.SetNoImplicit(False)
    for idx in sorted((a.GetIdx() for a in rw.GetAtoms() if a.HasProp("drop")), reverse=True):
        rw.RemoveAtom(idx)
    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    mol = Chem.AddHs(mol)
    new_of = {a.GetIntProp("orig"): a.GetIdx() for a in mol.GetAtoms() if a.HasProp("orig")}

    labels: list[Optional[tuple[int, str, str]]] = [None] * mol.GetNumAtoms()

    def hs(i):
        return [nb.GetIdx() for nb in mol.GetAtomWithIdx(i).GetNeighbors() if nb.GetAtomicNum() == 1]

    ace = {k: new_of[v] for k, v in (("C", ace_c), ("O", ace_o), ("CH3", ace_ch3))}
    for nm, i in ace.items():
        labels[i] = (1, "ACE", nm)
    for k, h in enumerate(hs(ace["CH3"]), 1):
        labels[h] = (1, "ACE", f"HH3{k}")
    last = len(info) + 2
    nme = {"N": new_of[nme_n], "CA": new_of[nme_c]}
    for nm, i in nme.items():
        labels[i] = (last, "NMA", nm)
    labels[hs(nme["N"])[0]] = (last, "NMA", "H")
    for k, h in enumerate(hs(nme["CA"]), 1):
        labels[h] = (last, "NMA", f"HA{k}")
    for k, r in enumerate(info):
        resnum, resname = k + 2, r["name"]
        n, ca, c = new_of[r["N"]], new_of[r["CA"]], new_of[r["C"]]
        o = [nb.GetIdx() for nb in mol.GetAtomWithIdx(c).GetNeighbors()
             if nb.GetAtomicNum() == 8][0]
        prev_c = ace["C"] if k == 0 else new_of[info[k - 1]["C"]]
        next_n = nme["N"] if k == len(info) - 1 else new_of[info[k + 1]["N"]]
        names = {n: "N", ca: "CA", c: "C", o: "O"}
        if hs(n):
            names[hs(n)[0]] = "H"
        ca_h = hs(ca)
        for h, nm in zip(ca_h, ["HA"] if len(ca_h) == 1 else ["HA2", "HA3"]):
            names[h] = nm
        for j, nm in _greek_names(mol, ca, {n, c, prev_c, next_n}).items():
            nm = (rename or {}).get(resname, {}).get(nm, nm)
            names[j] = nm
            for h, hn in zip(hs(j), _hydrogen_names(nm, len(hs(j)))):
                names[h] = hn
        for i, nm in names.items():
            labels[i] = (resnum, resname, nm)
    if any(lab is None for lab in labels):
        raise NcaaError("Unlabelled atoms in test peptide")
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    if AllChem.EmbedMolecule(mol, params) != 0:
        raise NcaaError("Peptide embedding failed")
    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    return mol, labels


def peptide_pdb(mol: Chem.Mol, labels: list[tuple[int, str, str]]) -> str:
    pos = mol.GetConformer().GetPositions()
    order = sorted(range(mol.GetNumAtoms()), key=lambda i: (labels[i][0], i))
    lines = []
    for serial, i in enumerate(order, 1):
        resnum, resname, name = labels[i]
        el = mol.GetAtomWithIdx(i).GetSymbol()
        pdbname = f" {name:<3}" if len(name) < 4 else name
        x, y, z = pos[i]
        lines.append(f"ATOM  {serial:5d} {pdbname:<4} {resname:<3}  {resnum:4d}    "
                     f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {el:>2}")
    return "\n".join(lines) + "\n"  # no TER/END (see capped_pdb)


_PRM_SECTIONS = ("[options]", "[atom_types]", "[bonds]", "[angles]", "[torsions]", "[impropers]")


def merge_prm(host_prm: os.PathLike | str, fragments: list[os.PathLike | str], out: os.PathLike | str) -> Path:
    """Write ``host_prm`` with each fragment's sections appended to the matching host section."""
    def sections(text: str) -> dict[str, list[str]]:
        cur, out_ = None, defaultdict(list)
        for line in text.splitlines():
            if line.strip().lower() in _PRM_SECTIONS:
                cur = line.strip().lower()
                continue
            if cur:
                out_[cur].append(line)
        return out_

    host = sections(Path(host_prm).read_text())
    frags = [sections(Path(f).read_text()) for f in fragments]
    lines = [f"* merged: {Path(host_prm).name} + " + ", ".join(Path(f).name for f in fragments)]
    for sec in _PRM_SECTIONS:
        lines.append(sec)
        lines += host.get(sec, [])
        for f in frags:
            lines += f.get(sec, [])
        lines.append("")
    out = Path(out)
    out.write_text("\n".join(lines) + "\n")
    return out


def run_qprep_check(workdir: os.PathLike | str, pdb_text: str, libs: list[os.PathLike | str],
                    prm: os.PathLike | str, qprep: os.PathLike | str) -> dict:
    """Build a vacuum topology with qprep; return missing-parameter lines and the total charge."""
    import subprocess

    wd = Path(workdir)
    wd.mkdir(parents=True, exist_ok=True)
    (wd / "peptide.pdb").write_text(pdb_text)
    inp = [f"rl {Path(lib).resolve()}" for lib in libs]
    inp += [f"rprm {Path(prm).resolve()}", "rp peptide.pdb", "boundary 1 0. 0. 0. 40.",
            "maketop peptide", "writetop peptide.top", "q"]
    (wd / "qprep.inp").write_text("\n".join(inp) + "\n")
    with open(wd / "qprep.inp") as stdin:
        proc = subprocess.run([str(qprep)], stdin=stdin, cwd=wd, capture_output=True, text=True, timeout=300)
    text = proc.stdout + proc.stderr
    (wd / "qprep.out").write_text(text)
    missing = [line.strip() for line in text.splitlines() if "Missing" in line or "MISSING" in line]
    errors = [line.strip() for line in text.splitlines() if "ERROR" in line.upper() and ">>>" in line]
    charge = None
    for line in text.splitlines():
        m = re.search(r"[Tt]otal charge.*?(-?\d+\.\d+)", line)
        if m:
            charge = float(m.group(1))
    return {"missing": missing, "errors": errors, "total_charge": charge,
            "topology_written": (wd / "peptide.top").exists(), "output": text}


#: The prototype's test residues: code -> (description, free amino-acid SMILES, renames).
TEST_RESIDUES = {
    "NLE": ("L-norleucine", "N[C@@H](CCCC)C(=O)O", None),
    "ABA": ("L-2-aminobutyric acid", "CC[C@H](N)C(=O)O", None),
    "PFF": ("4-fluoro-L-phenylalanine", "N[C@@H](Cc1ccc(F)cc1)C(=O)O", {"FH": "F"}),
    "DAL": ("D-alanine", "C[C@@H](N)C(=O)O", None),
}


def main(argv: Optional[list[str]] = None) -> None:
    """``python -m QligFEP.ncaa_params CODE SMILES [options]`` (or ``--test-set``)."""
    import argparse

    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("code", nargs="?", help="three-character residue name")
    ap.add_argument("smiles", nargs="?", help="free amino acid or capped ACE-X-NME SMILES")
    ap.add_argument("--description", default="")
    ap.add_argument("--backbone", choices=list(BACKBONE_MODES), default="opls")
    ap.add_argument("--charges", choices=["auto", "am1bcc", "nagl"], default="auto")
    ap.add_argument("--forcefield", default=DEFAULT_FORCEFIELD)
    ap.add_argument("--rename", action="append", default=[], metavar="OLD=NEW", help="rename a side-chain atom")
    ap.add_argument("--out", default=".", help="output directory")
    ap.add_argument("--test-set", action="store_true", help="build NLE, ABA, PFF, DAL in both backbone modes")
    args = ap.parse_args(argv)
    if args.test_set:
        jobs = [(c, d, smi, rn, mode) for c, (d, smi, rn) in TEST_RESIDUES.items() for mode in BACKBONE_MODES]
    else:
        if not (args.code and args.smiles):
            ap.error("CODE and SMILES are required unless --test-set is given")
        rn = dict(item.split("=", 1) for item in args.rename) or None
        jobs = [(args.code, args.description, args.smiles, rn, args.backbone)]
    for code, desc, smi, rn, mode in jobs:
        res = build_residue(code, smi, description=desc, backbone=mode, charge_method=args.charges,
                            forcefield=args.forcefield, rename=rn)
        out = Path(args.out) / mode if args.test_set else Path(args.out)
        paths = res.write(out)
        print(f"{code} [{mode}] -> {paths['lib']}")


if __name__ == "__main__":
    main()
