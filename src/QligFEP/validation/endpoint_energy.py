"""Endpoint-energy validation of QresFEP dual-topology mutations.

Validation-ladder steps 2-4 for the hybrid residue QresFEP writes:

2. **Endpoint recovery.** At each end of the transformation the dual-topology
   Hamiltonian, evaluated by Q on fixed coordinates, must equal the Hamiltonian
   of the pure wild type / pure mutant on the same coordinates, except for terms
   that are *deliberately* different. The only deliberate difference allowed is
   the bonded energy of the ghost branch (the side chain that is switched off at
   that end keeps its internal bonds, angles, torsions and impropers, and its
   attachment terms to the shared backbone, as is standard for dual topology).
   Restraints are left out of the energy runs and listed separately.
3. **No A-B nonbonded interaction.** Wild-type-only and mutant-only atoms must not
   interact, in any state. This is checked in the engine with an
   inclusion-exclusion probe: a four-state FEP file that switches each branch's
   charges and Lennard-Jones types fully on or off (no soft core). The cross term
   ``E(on,on) - E(on,off) - E(off,on) + E(off,off)`` is exactly the A-B
   interaction, and must vanish. The same probe without ``[excluded_pairs]`` is a
   negative control showing that the probe would see an interaction.
4. **Cross-branch bonded terms.** Every bonded term in the hybrid topology whose
   atoms include both a wild-type-only and a mutant-only atom must be removed by
   the FEP file or carry a zero force constant, in every state of both stages.

The system is the reference peptide QresFEP builds for the tripeptide leg
(ACE-flank-X-flank-NMA, from :func:`QligFEP.peptide_caps.build_reference_peptide`),
in the gas phase, with every pair inside the cut-offs and no LRF. The hybrid
library, merged parameter file and FEP files are produced by the production
:class:`QligFEP.qresfep.QresFEP` methods; only the qprep step is replaced by a
gas-phase one (no water, no counter-ions). The pure endpoints are built from the
standard library and parameter file on the very same coordinates.

Energies come from ``qdyn`` at step 1 of a run from rest with a 1e-6 fs time step
(qdyn never writes the energy file at step 0). The Q-atom part of every run is
read at double precision from the binary energy file, the rest of the system from
the log, which Q prints to 0.01 kcal/mol. Bonded terms are additionally evaluated
term by term in Python (Q's own functional forms, cross-checked against ``qdyn``),
which is what attributes each deviation to a named term.

Known deviations, reported rather than failed:

* ghost-branch bonded terms (deliberate; split into *internal* terms and
  *anchoring* terms that also span a real backbone atom, e.g. ``N-CA-cb``);
* Lennard-Jones precision: Q topologies store LJ ``A``/``B`` with two decimals,
  FEP files with four, so any Q-atom's LJ differs from its topology twin by
  ~1e-3 kcal/mol. The pure endpoints therefore take the mutated residue's LJ from
  ``[atom_types]`` too, and the topology-LJ difference is printed separately;
* production restraints (WT-mutant distance restraints, the reference peptide's
  CA anchor) are not in the energy runs; the distance restraints are listed with
  their energy at the test geometry.

Usage::

    python -m QligFEP.validation.endpoint_energy LEU39ALA PHE153LEU ASN55GLY GLY30ALA LYS16ALA \\
        --structure tutorials/T4L/2LZM_prep.pdb --chain A --workdir endpoint_runs
"""

from __future__ import annotations

import argparse
import itertools
import math
import re
import shutil
import struct
import subprocess
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .. import SRC
from ..IO import get_force_field_paths
from ..peptide_caps import build_reference_peptide
from ..qresfep import QRESFEP_FORCE_FIELD, QresFEP

#: Bonded term kinds, in Q's order.
BONDED = ("bond", "angle", "torsion", "improper")
#: Nonbonded term kinds.
NONBONDED = ("el", "vdW")
#: Every column of the per-term table.
TERMS = BONDED + NONBONDED

#: Mutations the harness is exercised on by default (T4 lysozyme numbering).
DEFAULT_MUTATIONS = ("LEU39ALA", "PHE153LEU", "ASN55GLY", "GLY30ALA", "LYS16ALA")
DEFAULT_STRUCTURE = SRC.parent / "tutorials" / "T4L" / "2LZM_prep.pdb"

#: Tolerance on a per-term residual, kcal/mol. qdyn prints the non-Q-atom part of
#: the energy to 0.01, and a residual combines two such numbers.
LOG_TOLERANCE = 0.02
#: Tolerance on quantities read entirely at double precision (energy file, Python).
EXACT_TOLERANCE = 1e-6

#: Sphere radius for the gas-phase topology; large enough that nothing is restrained.
_SPHERE_RADIUS = 30.0


class EndpointEnergyError(RuntimeError):
    """The harness could not build or evaluate a case."""


# ----------------------------------------------------------------------
# Q binaries
# ----------------------------------------------------------------------


def q_binary(name: str) -> Path:
    """Path of a Q engine binary (``qprep``, ``qdyn``) as QligFEP is configured."""
    from ..settings.settings import BIN

    return Path(BIN) / name


def binaries_available() -> bool:
    """True when qprep and serial qdyn exist and qdyn can start."""
    for name in ("qprep", "qdyn"):
        if not q_binary(name).exists():
            return False
    try:
        result = subprocess.run(
            [str(q_binary("qdyn"))], input="", capture_output=True, text=True, timeout=30
        )
    except (OSError, subprocess.TimeoutExpired):
        return False
    return "error while loading shared libraries" not in result.stderr


def _run(binary: str, args: list[str], cwd: Path, stdin: str | None = None, log: str = "") -> str:
    result = subprocess.run(
        [str(q_binary(binary)), *args], cwd=cwd, input=stdin, capture_output=True, text=True
    )
    out = result.stdout + result.stderr
    if log:
        (cwd / log).write_text(out)
    if result.returncode != 0:
        raise EndpointEnergyError(f"{binary} {' '.join(args)} failed in {cwd}:\n{out[-2000:]}")
    return out


# ----------------------------------------------------------------------
# Q topology and bonded energies
# ----------------------------------------------------------------------


@dataclass(frozen=True)
class Atom:
    index: int  # 1-based topology index
    name: str
    resnum: int
    resname: str


@dataclass(frozen=True)
class Term:
    """One bonded term of a Q topology (one Fourier component, for torsions)."""

    kind: str
    atoms: tuple[int, ...]  # 1-based topology indices
    params: tuple[float, ...]

    def energy(self, coords: np.ndarray, improper_type: int = 2) -> float:
        x = [coords[i - 1] for i in self.atoms]
        if self.kind == "bond":
            k, r0 = self.params
            return 0.5 * k * (np.linalg.norm(x[1] - x[0]) - r0) ** 2
        if self.kind == "angle":
            k, theta0, ub_k, _ = self.params
            if ub_k:
                raise EndpointEnergyError("Urey-Bradley angle terms are not supported")
            rji, rjk = x[0] - x[1], x[2] - x[1]
            cos = np.dot(rji, rjk) / (np.linalg.norm(rji) * np.linalg.norm(rjk))
            theta = math.acos(max(-1.0, min(1.0, cos)))
            return 0.5 * k * (theta - math.radians(theta0)) ** 2
        phi = _q_dihedral(*x)
        if self.kind == "torsion":
            fk, mult, delta, paths = self.params
            return fk * (1.0 + math.cos(mult * phi - math.radians(delta))) / paths
        if self.kind == "improper":
            fk, imp0 = self.params
            if improper_type == 2:  # periodic
                return fk * (1.0 + math.cos(2.0 * phi - math.radians(imp0)))
            arg = phi - math.radians(imp0)
            arg -= 2.0 * math.pi * round(arg / (2.0 * math.pi))
            return 0.5 * fk * arg**2
        raise ValueError(self.kind)


def _q_dihedral(xi, xj, xk, xl) -> float:
    """Dihedral angle with Q's sign convention (md.f90 ``torsion``)."""
    rji, rjk, rkl = xi - xj, xk - xj, xl - xk
    rnj = np.cross(rji, rjk)
    rnk = -np.cross(rjk, rkl)
    scp = np.dot(rnj, rnk) / (np.linalg.norm(rnj) * np.linalg.norm(rnk))
    phi = math.acos(max(-1.0, min(1.0, scp)))
    if np.dot(rjk, np.cross(rnj, rnk)) < 0:
        phi = -phi
    return phi


@dataclass
class QTopology:
    """The parts of a Q topology the harness needs, with atom names from qprep's PDB."""

    path: Path
    atoms: list[Atom]
    coords: np.ndarray
    charges: np.ndarray
    terms: dict[str, list[Term]]
    improper_type: int

    def energy(self, kind: str, removed: set[tuple[int, ...]] = frozenset()) -> float:
        return sum(
            t.energy(self.coords, self.improper_type)
            for t in self.terms[kind]
            if _canonical(t.kind, t.atoms) not in removed
        )

    def atom(self, index: int) -> Atom:
        return self.atoms[index - 1]


def _canonical(kind: str, atoms: tuple) -> tuple:
    """Order-independent key of a bonded term (Q matches a term or its reverse)."""
    reverse = tuple(reversed(atoms))
    return min(atoms, reverse)


def _header_line(lines: list[str], text: str) -> int:
    for number, line in enumerate(lines):
        if text in line and "=" in line:
            return number
    raise EndpointEnergyError(f"Section {text!r} not found in topology")


def _tokens_after(lines: list[str], start: int, count: int) -> tuple[list[str], int]:
    tokens: list[str] = []
    line = start + 1
    while len(tokens) < count:
        tokens += lines[line].split()
        line += 1
    return tokens[:count], line


def read_q_topology(top: Path, pdb: Path) -> QTopology:
    """Read bonded terms, coordinates and charges of a Q topology.

    Args:
        top: The topology written by ``qprep`` (``writetop``).
        pdb: The PDB ``qprep`` wrote from that topology (``wp``), for atom names.
    """
    lines = Path(top).read_text().splitlines()

    def counts(text):
        number = _header_line(lines, text)
        return number, [int(v) for v in lines[number].split("=")[0].split()]

    number, (natoms, _) = counts("Total no. of atoms")
    values, _ = _tokens_after(lines, number, 3 * natoms)
    coords = np.array(values, float).reshape(natoms, 3)

    number, (ncharges,) = counts("No. of atomic charges")
    values, _ = _tokens_after(lines, number, ncharges)
    charges = np.array(values, float)

    terms: dict[str, list[Term]] = {}
    improper_type = 2
    layout = {
        "bond": ("No. of bonds", "No. of bond codes", 2),
        "angle": ("No. of angles", "No. of angle codes", 3),
        "torsion": ("No. of torsions", "No. of torsion codes", 4),
        "improper": ("No. of impropers", "No. of improper codes", 4),
    }
    for kind, (list_header, code_header, width) in layout.items():
        number, (nterms, _) = counts(list_header)
        values, _ = _tokens_after(lines, number, (width + 1) * nterms)
        entries = [values[i : i + width + 1] for i in range(0, len(values), width + 1)]
        number, header_counts = counts(code_header)
        if kind == "improper":
            improper_type = header_counts[1]
        parameters = {}
        for line in lines[number + 1 : number + 1 + header_counts[0]]:
            fields = line.split()
            parameters[int(fields[0])] = tuple(float(v) for v in fields[1:])
        terms[kind] = [
            Term(kind, tuple(int(v) for v in entry[:width]), parameters[int(entry[width])])
            for entry in entries
            if int(entry[width]) != 0
        ]

    atoms = []
    for line in Path(pdb).read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            atoms.append(
                Atom(len(atoms) + 1, line[12:16].strip(), int(line[22:26]), line[17:21].strip())
            )
    if len(atoms) != natoms:
        raise EndpointEnergyError(f"{pdb} has {len(atoms)} atoms, {top} has {natoms}")
    return QTopology(Path(top), atoms, coords, charges, terms, improper_type)


# ----------------------------------------------------------------------
# FEP files
# ----------------------------------------------------------------------


def read_fep_sections(path: Path) -> dict[str, list[str]]:
    """Split a Q FEP file into its sections (comment lines dropped)."""
    sections: dict[str, list[str]] = {}
    current = None
    for line in Path(path).read_text().splitlines():
        stripped = line.split("!")[0].strip()
        if stripped.startswith("[") and stripped.endswith("]"):
            current = stripped[1:-1]
            sections[current] = []
        elif current is not None and stripped and not stripped.startswith("*"):
            sections[current].append(stripped)
    return sections


def fep_removed_terms(sections: dict[str, list[str]], state: int) -> dict[str, set[tuple]]:
    """Bonded terms a FEP file removes in one state (0-based), as canonical keys.

    Raises:
        EndpointEnergyError: If the file redefines a term with a non-zero type;
            QresFEP never does, and the harness does not model it.
    """
    removed: dict[str, set[tuple]] = {kind: set() for kind in BONDED}
    widths = {"bond": 2, "angle": 3, "torsion": 4, "improper": 4}
    for kind, width in widths.items():
        for line in sections.get(f"change_{kind}s", []):
            fields = [int(v) for v in line.split()]
            atoms, code = tuple(fields[:width]), fields[width + state]
            if code != 0:
                raise EndpointEnergyError(f"FEP redefines {kind} {atoms} with type {code}")
            removed[kind].add(_canonical(kind, atoms))
    return removed


# ----------------------------------------------------------------------
# qdyn energies
# ----------------------------------------------------------------------


@dataclass
class EngineEnergies:
    """Energies of one qdyn run at the input coordinates."""

    solute: dict[str, float]  # non-Q-atom part (E%p bonded, E%pp nonbonded), from the log
    q_states: list[dict[str, float]]  # per state, from the energy file (double precision)

    def total(self, state: int = 0) -> dict[str, float]:
        """Full energy per term of one state: solute part plus Q-atom part."""
        if not self.q_states:
            return dict(self.solute)
        q = self.q_states[state]
        return {term: self.solute[term] + q[term] for term in TERMS}


_MD_INPUT = """[MD]
steps                     2
stepsize                  0.000001
temperature               1
bath_coupling             100
random_seed               1
initial_temperature       0.0
constrain_solvent         off
constrain_hydrogens       off
constrain_solute          off
lrf                       off

[cut-offs]
solute_solvent            99
solute_solute             99
solvent_solvent           99
q_atom                    99

[sphere]
shell_force               0.0
shell_radius              {radius}

[intervals]
output                    1
non_bond                  1
energy                    1

[files]
topology                  {topology}
final                     {name}.re
energy                    {name}.en
{fep}
"""


def run_qdyn(directory: Path, name: str, topology: str, fep: str | None, nstates: int) -> EngineEnergies:
    """Evaluate the energy of a topology (and FEP file) at its own coordinates."""
    fep_lines = ""
    if fep:
        lambdas = " ".join(["1.0"] + ["0.0"] * (nstates - 1))
        fep_lines = f"fep                       {fep}\n\n[lambdas]\n{lambdas}\n"
    (directory / f"{name}.inp").write_text(
        _MD_INPUT.format(radius=_SPHERE_RADIUS, topology=topology, name=name, fep=fep_lines)
    )
    log = _run("qdyn", [f"{name}.inp"], directory, log=f"{name}.log")
    solute = _parse_step0_solute(log)
    q_states = _read_energy_file(directory / f"{name}.en", nstates) if fep else []
    return EngineEnergies(solute, q_states)


def _fixed(line: str, count: int) -> list[float]:
    values = []
    for i in range(count):
        chunk = line[16 + 10 * i : 26 + 10 * i]
        try:
            values.append(float(chunk))
        except ValueError:
            values.append(float("nan"))  # Q printed ********
    return values


def _parse_step0_solute(log: str) -> dict[str, float]:
    lines = log.splitlines()
    # qdyn never writes the energy file at step 0, so both the log and the energy
    # file are read at step 1. With a 1e-6 fs step from rest, step-1 coordinates
    # equal the input ones to ~1e-14 A.
    start = next(i for i, line in enumerate(lines) if "Energy summary at step      1" in line)
    for line in lines[start:]:
        if line.startswith("solute "):
            el, vdw, bond, angle, torsion, improper = _fixed(line, 6)
            return {"el": el, "vdW": vdw, "bond": bond, "angle": angle,
                    "torsion": torsion, "improper": improper}
    raise EndpointEnergyError("No final solute energy line")


def _read_energy_file(path: Path, nstates: int) -> list[dict[str, float]]:
    """First frame of a qdyn energy file (Fortran unformatted, see nrgy.f90 ``put_ene``)."""
    data = Path(path).read_bytes()
    records, offset = [], 0
    while offset < len(data) and len(records) < nstates:
        (length,) = struct.unpack_from("<i", data, offset)
        payload = data[offset + 4 : offset + 4 + length]
        offset += length + 8
        if length == 4 + 15 * 8:
            records.append(payload)
    states = []
    for payload in records:
        values = struct.unpack("<i15d", payload)
        (_, _lambda, _total, bond, angle, torsion, improper, qx_el, qx_vdw, *_rest) = values
        states.append({"bond": bond, "angle": angle, "torsion": torsion, "improper": improper,
                       "el": qx_el, "vdW": qx_vdw})
    if len(states) != nstates:
        raise EndpointEnergyError(f"{path}: expected {nstates} states, read {len(states)}")
    return states


# ----------------------------------------------------------------------
# Building a case
# ----------------------------------------------------------------------


def q_residue_number(structure: Path, position: int, chain: str) -> int:
    """The positional (Q) residue number QresFEP gives a PDB residue."""
    seen: dict[tuple, int] = {}
    for line in Path(structure).read_text().splitlines():
        if not line.startswith(("ATOM", "HETATM")) or line[17:20] in ("HOH", "SOL", "WAT"):
            continue
        key = (line[21], line[22:27])
        seen.setdefault(key, len(seen) + 1)
        if line[21] == chain and int(line[22:26]) == position:
            return seen[key]
    raise EndpointEnergyError(f"Residue {position} of chain {chain} not in {structure}")


def involves_proline(mutation: str) -> bool:
    """True if either side of a mutation string is proline (``P`` or ``PRO``)."""
    parts = re.split(r"\d+", mutation.strip().upper())
    return any(code in ("P", "PRO") for code in parts)


def _pdb_line(serial: int, name: str, resname: str, resnum: int, xyz) -> str:
    field_ = name if len(name) == 4 else f" {name:<3}"
    return (
        f"ATOM  {serial:5d} {field_}{'':1}{resname:<4}{'':1}{resnum:4d}{'':4}"
        f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00"
    )


def _qprep_input(libraries: list[str], prm: str, pdb: str, center, name: str) -> str:
    centre = " ".join(f"{c:.3f}" for c in center)
    return "\n".join(
        [f"rl {lib}" for lib in libraries]
        + [
            f"rprm {prm}",
            f"rp {pdb}",
            f"boundary 1 {centre} {_SPHERE_RADIUS}",
            f"maketop {name}",
            f"writetop {name}.top",
            f"wp {name}_p.pdb y",
            "q",
        ]
    ) + "\n"


@dataclass
class Case:
    """Everything built for one mutation."""

    mutation: str
    directory: Path
    qresfep: QresFEP
    hybrid: QTopology
    pure: dict[str, QTopology]  # "wild_type" / "mutant"
    roles: dict[int, str]  # hybrid topology index -> "shared" | "wild_type" | "mutant"
    hybrid_residue: int  # residue number of the hybrid in the peptide
    restraints: list[str]

    @property
    def stage_files(self) -> dict[str, tuple[str, int]]:
        """Which FEP file and (0-based) state is each end of the transformation.

        QresFEP renders a "first-stage" file (state A = wild type) and a
        "second-stage" file (state B = mutant); out of glycine the file names are
        swapped (:meth:`QresFEP.write_fep_files`).
        """
        first, second = ("FEP2.fep", "FEP1.fep") if self.qresfep.from_gly else ("FEP1.fep", "FEP2.fep")
        return {"wild_type": (first, 0), "mutant": (second, 1)}


def build_case(
    mutation: str,
    structure: Path,
    chain: str,
    mutant_pdb: Path,
    workdir: Path,
    flanks: str = "A",
) -> Case:
    """Build the hybrid peptide with the production QresFEP code, and both pure endpoints.

    Args:
        mutation: e.g. ``LEU39ALA``, in the structure's numbering.
        structure: Prepared protein PDB (with hydrogens) holding the wild type.
        chain: Chain of the mutated residue.
        mutant_pdb: The mutant residue alone on the wild-type backbone (PyMOL
            mutagenesis output, as ``setup_resFEP`` builds it).
        workdir: Where to build; a subdirectory per mutation is created.
        flanks: Reference-peptide flanks (``A``, ``G``, ``X``).
    """
    if involves_proline(mutation):
        raise EndpointEnergyError(f"{mutation}: proline mutations are not supported by QresFEP yet")
    directory = Path(workdir).resolve() / mutation
    if directory.exists():
        shutil.rmtree(directory)
    directory.mkdir(parents=True)

    q = QresFEP(mutation, chain, "tripeptide", QRESFEP_FORCE_FIELD, "LOCAL", workdir=directory)
    shutil.copy(mutant_pdb, q.mutant_pdb_path)
    q.protein_pdb = Path(structure).resolve()
    q.q_position = q_residue_number(structure, q.position, chain)

    # --- production code path: hybrid library, zero-force probe, merged parameters
    q.create_environment()
    q.read_pdb()
    residue_xyz = np.array([[a[8], a[9], a[10]] for a in q.pdb[q.q_position]], float)
    q.center = [round(float(c), 3) for c in residue_xyz.mean(axis=0)]
    q.radius = q.shell_radius = _SPHERE_RADIUS
    q.write_hybrid_lib()
    q.find_missing_bonded()
    q.write_merged_prm()

    # --- the reference peptide, as _write_reference_peptide builds it, minus ions
    peptide = build_reference_peptide([q.pdb[q.q_position]], flanks)
    inputs = q.inputfiles
    with open(inputs / "complex.pdb", "w") as out:
        for serial, atom in enumerate(peptide, start=1):
            out.write(_pdb_line(serial, atom[2], atom[4], atom[6], atom[8:11]) + "\n")
    xyz = np.array([a[8:11] for a in peptide], float)
    center = xyz.mean(axis=0)

    # --- gas-phase qprep of the hybrid (production adds water and ions here)
    (inputs / "hybrid.inp").write_text(
        _qprep_input([q.hybrid_lib_name, q.ff_lib_name], q.prm_name, "complex.pdb", center, "hybrid")
    )
    _run("qprep", [], inputs, stdin=(inputs / "hybrid.inp").read_text(), log="hybrid.out")
    shutil.copy(inputs / "hybrid_p.pdb", inputs / "top_p.pdb")  # what QresFEP reads back
    q._read_topology_atom_ids()
    q.write_fep_files()
    restraints = [line for line in q._distance_restraints().splitlines() if line.strip()]

    hybrid = read_q_topology(inputs / "hybrid.top", inputs / "hybrid_p.pdb")
    hybrid_residue = next(a.resnum for a in hybrid.atoms if a.resname == q.hybrid_name)
    roles = {}
    for atom in hybrid.atoms:
        if atom.resnum != hybrid_residue or atom.name in q.backbone:
            roles[atom.index] = "shared"
        elif atom.name.islower():
            roles[atom.index] = "mutant"
        else:
            roles[atom.index] = "wild_type"

    # --- pure endpoints on the same coordinates, standard library and parameters
    lib_path, prm_path = get_force_field_paths(QRESFEP_FORCE_FIELD)
    shutil.copy(prm_path, inputs / Path(prm_path).name)
    pure = {}
    for end, residue in (("wild_type", q.wild_type), ("mutant", q.mutant)):
        lines = []
        for atom in hybrid.atoms:
            role = roles[atom.index]
            if role not in ("shared", end):
                continue
            name = atom.name.upper() if role == "mutant" else atom.name
            resname = residue if atom.resnum == hybrid_residue else atom.resname
            lines.append(_pdb_line(len(lines) + 1, name, resname, atom.resnum,
                                   hybrid.coords[atom.index - 1]))
        (inputs / f"{end}.pdb").write_text("\n".join(lines) + "\nEND\n")
        (inputs / f"{end}.inp").write_text(
            _qprep_input([q.ff_lib_name], Path(prm_path).name, f"{end}.pdb", center, end)
        )
        _run("qprep", [], inputs, stdin=(inputs / f"{end}.inp").read_text(), log=f"{end}.out")
        pure[end] = read_q_topology(inputs / f"{end}.top", inputs / f"{end}_p.pdb")
        if len(pure[end].atoms) != len(lines):
            raise EndpointEnergyError(f"qprep added atoms to the pure {end} peptide")

    return Case(mutation, directory, q, hybrid, pure, roles, hybrid_residue, restraints)


# ----------------------------------------------------------------------
# Analysis
# ----------------------------------------------------------------------


@dataclass
class TermNote:
    """One bonded term that differs between a hybrid end and its pure endpoint."""

    category: str  # ghost | cross-active | mismatch | extra | missing
    kind: str
    atoms: str
    energy: float  # contribution to (hybrid - pure)
    detail: str = ""


@dataclass
class EndResult:
    """Comparison of one end of the hybrid with its pure endpoint."""

    end: str
    fep: str
    state: int
    hybrid: dict[str, float]  # engine, full system
    pure: dict[str, float]
    deliberate: dict[str, float]  # ghost-branch bonded energy (bonded kinds)
    unexpected: dict[str, float]  # everything else the term-by-term comparison explains
    notes: list[TermNote]
    python_check: dict[str, float]  # max |python - qdyn| for bonded kinds (hybrid and pure)
    solute_nonbonded_equal: bool
    #: pure endpoint with FEP-file LJ minus pure endpoint with topology LJ (see _pure_fep)
    lj_precision: dict[str, float] = field(default_factory=dict)

    @property
    def delta(self) -> dict[str, float]:
        return {t: self.hybrid[t] - self.pure[t] for t in TERMS}

    @property
    def residual(self) -> dict[str, float]:
        return {
            t: self.delta[t] - self.deliberate.get(t, 0.0) - self.unexpected.get(t, 0.0)
            for t in TERMS
        }

    @property
    def discrepancies(self) -> list[TermNote]:
        return [n for n in self.notes if n.category != "ghost"]


@dataclass
class CrossTerm:
    kind: str
    atoms: str
    status: str  # how it is neutralised, or ACTIVE
    active_in: list[str] = field(default_factory=list)


@dataclass
class CaseResult:
    mutation: str
    ends: dict[str, EndResult]
    cross_terms: list[CrossTerm]
    probe: dict[str, float]  # cross el/vdW with and without [excluded_pairs]
    unexcluded_pairs: list[str]
    intermediate_gap: dict[str, float]
    restraints: list[tuple[str, float]]

    @property
    def active_cross_terms(self) -> list[CrossTerm]:
        return [c for c in self.cross_terms if c.status == "ACTIVE"]


def _label(top: QTopology, atoms) -> str:
    return "-".join(top.atom(i).name for i in atoms)


def _grouped(top: QTopology, kind: str, key_of, removed: set) -> dict[tuple, list[Term]]:
    groups: dict[tuple, list[Term]] = defaultdict(list)
    for term in top.terms[kind]:
        if _canonical(kind, term.atoms) in removed:
            continue
        key = key_of(term)
        if key is not None:
            groups[key].append(term)
    return groups


def compare_end(
    case: Case, end: str, hybrid_engine: EngineEnergies, pure_engine: EngineEnergies
) -> EndResult:
    """Compare one end of the hybrid with the pure endpoint, term by term."""
    fep, state = case.stage_files[end]
    removed = fep_removed_terms(read_fep_sections(case.qresfep.inputfiles / fep), state)
    hybrid, pure = case.hybrid, case.pure[end]
    ghost_role = "mutant" if end == "wild_type" else "wild_type"

    pure_index = {(a.resnum, a.name): a.index for a in pure.atoms}

    def mapped(index: int):
        atom = hybrid.atom(index)
        role = case.roles[index]
        if role == ghost_role:
            return None
        name = atom.name.upper() if role == "mutant" else atom.name
        return pure_index[(atom.resnum, name)]

    notes: list[TermNote] = []
    deliberate = {t: 0.0 for t in TERMS}
    unexpected = {t: 0.0 for t in TERMS}
    python_check = {}

    for kind in BONDED:
        # Split hybrid terms by which branch-only atoms they touch.
        real_groups: dict[tuple, list[Term]] = defaultdict(list)
        for term in hybrid.terms[kind]:
            if _canonical(kind, term.atoms) in removed[kind]:
                continue
            roles = {case.roles[i] for i in term.atoms} - {"shared"}
            energy = term.energy(hybrid.coords, hybrid.improper_type)
            label = _label(hybrid, term.atoms)
            if roles == {"wild_type", "mutant"}:
                if energy or any(term.params[:1]):
                    notes.append(TermNote("cross-active", kind, label, energy, f"params {term.params}"))
                    unexpected[kind] += energy
            elif ghost_role in roles:
                deliberate[kind] += energy
                # "internal": ghost atoms plus at most the attachment atom CA, so its
                # energy does not depend on the rest of the system. "anchoring":
                # also spans another real atom (N-CA-cb, N-CA-cb-cg, ...), so it
                # couples the ghost to the backbone conformation and need not cancel
                # exactly between the protein and reference legs.
                anchors = {
                    i for i in term.atoms
                    if case.roles[i] != ghost_role
                    and (hybrid.atom(i).name, hybrid.atom(i).resnum) != ("CA", case.hybrid_residue)
                }
                notes.append(TermNote("ghost", kind, label, energy, "anchoring" if anchors else "internal"))
            else:
                key = _canonical(kind, tuple(mapped(i) for i in term.atoms))
                real_groups[key].append(term)

        pure_groups = _grouped(pure, kind, lambda t: _canonical(kind, t.atoms), set())
        for key in sorted(set(real_groups) | set(pure_groups)):
            h_terms, p_terms = real_groups.get(key, []), pure_groups.get(key, [])
            e_h = sum(t.energy(hybrid.coords, hybrid.improper_type) for t in h_terms)
            e_p = sum(t.energy(pure.coords, pure.improper_type) for t in p_terms)
            if not p_terms:
                notes.append(TermNote("extra", kind, _label(hybrid, h_terms[0].atoms), e_h))
                unexpected[kind] += e_h
            elif not h_terms:
                notes.append(TermNote("missing", kind, _label(pure, p_terms[0].atoms), -e_p))
                unexpected[kind] -= e_p
            else:
                params_h = sorted(t.params for t in h_terms)
                params_p = sorted(t.params for t in p_terms)
                if params_h != params_p or abs(e_h - e_p) > EXACT_TOLERANCE:
                    types = _atom_types_note(case, h_terms[0].atoms, p_terms[0].atoms, pure)
                    notes.append(
                        TermNote("mismatch", kind, _label(pure, p_terms[0].atoms), e_h - e_p,
                                 f"hybrid {params_h} vs pure {params_p}{types}")
                    )
                    unexpected[kind] += e_h - e_p

        python_hybrid = hybrid.energy(kind, removed[kind])
        python_pure = pure.energy(kind)
        python_check[kind] = max(
            abs(python_hybrid - hybrid_engine.total(state)[kind]),
            abs(python_pure - pure_engine.total(0)[kind]),
        )

    solute_equal = all(
        abs(hybrid_engine.solute[t] - pure_engine.solute[t]) < 1e-9 for t in NONBONDED
    )
    return EndResult(
        end, fep, state + 1, hybrid_engine.total(state), pure_engine.total(0),
        deliberate, unexpected, notes, python_check, solute_equal,
    )


def _atom_types_note(case: Case, hybrid_atoms, pure_atoms, pure: QTopology) -> str:
    """Name atoms whose library type differs between the hybrid and pure residue."""
    hybrid_types = _residue_types(case.qresfep.inputfiles / case.qresfep.hybrid_lib_name)
    pure_types = _residue_types(case.qresfep.inputfiles / case.qresfep.ff_lib_name)
    out = []
    for h, p in zip(hybrid_atoms, pure_atoms):
        h_atom, p_atom = case.hybrid.atom(h), pure.atom(p)
        if h_atom.resnum != case.hybrid_residue:
            continue
        h_type = hybrid_types.get((case.qresfep.hybrid_name, h_atom.name))
        p_type = pure_types.get((p_atom.resname, p_atom.name))
        if h_type and p_type and h_type != p_type:
            out.append(f"{p_atom.name}: hybrid {h_type}, pure {p_type}")
    return f"; types {', '.join(out)}" if out else ""


def _residue_types(lib: Path) -> dict[tuple[str, str], str]:
    types, residue, in_atoms = {}, None, False
    for line in Path(lib).read_text().splitlines():
        stripped = line.split("!")[0].strip()
        if stripped.startswith("{"):
            residue, in_atoms = stripped[1 : stripped.index("}")], False
        elif stripped.startswith("["):
            in_atoms = stripped == "[atoms]"
        elif in_atoms and residue and stripped:
            fields = stripped.split()
            types[(residue, fields[1])] = fields[2]
    return types


def check_cross_terms(case: Case) -> list[CrossTerm]:
    """Step 4: every bonded term spanning both branches, and how it is neutralised."""
    files = {name: read_fep_sections(case.qresfep.inputfiles / name) for name in ("FEP1.fep", "FEP2.fep")}
    removed = {
        (name, state): fep_removed_terms(sections, state)
        for name, sections in files.items()
        for state in (0, 1)
    }
    result = []
    for kind in BONDED:
        for term in case.hybrid.terms[kind]:
            roles = {case.roles[i] for i in term.atoms}
            if not {"wild_type", "mutant"} <= roles:
                continue
            key = _canonical(kind, term.atoms)
            active = [
                f"{name} state {state + 1}"
                for (name, state), sets in removed.items()
                if key not in sets[kind]
            ]
            zero_k = term.params[0] == 0.0
            if not active:
                status = "removed by FEP in every state"
            elif zero_k:
                status = "zero force constant (find_missing_bonded)"
            else:
                status = "ACTIVE"
            result.append(CrossTerm(kind, _label(case.hybrid, term.atoms), status, active))
    return result


def unexcluded_cross_pairs(case: Case) -> list[str]:
    """Wild-type-only x mutant-only atom pairs absent from [excluded_pairs] of either file.

    Pairs Q never evaluates anyway (1-2 and 1-3 neighbours) are ignored.
    """
    bonded = defaultdict(set)
    for term in case.hybrid.terms["bond"]:
        i, j = term.atoms
        bonded[i].add(j)
        bonded[j].add(i)
    missing = []
    for name in ("FEP1.fep", "FEP2.fep"):
        pairs = set()
        for line in read_fep_sections(case.qresfep.inputfiles / name).get("excluded_pairs", []):
            fields = [int(v) for v in line.split()]
            if all(fields[2:]):
                pairs.add(frozenset(fields[:2]))
        wild = [i for i, r in case.roles.items() if r == "wild_type"]
        mutant = [i for i, r in case.roles.items() if r == "mutant"]
        for i, j in itertools.product(wild, mutant):
            one_three = j in bonded[i] or bonded[i] & bonded[j]
            if frozenset((i, j)) not in pairs and not one_three:
                missing.append(f"{name}: {_label(case.hybrid, (i, j))}")
    return missing


def _probe_fep(case: Case, with_exclusions: bool) -> str:
    """Four-state FEP: each branch fully charged/typed or fully off; no soft core."""
    q = case.qresfep
    fep, state = case.stage_files["wild_type"]
    sections = read_fep_sections(q.inputfiles / fep)
    # FEP index i is the i-th [atoms] entry of the hybrid library (lib numbering is not).
    library = [[str(i)] + entry.split()[1:4] for i, entry in enumerate(q.merged_lib["[atoms]"], 1)]
    charges = [line.split() for line in sections["change_charges"]]
    types = [line.split() for line in sections["change_atoms"]]

    switches = [(True, True), (True, False), (False, True), (False, False)]
    lines = ["[FEP]", "states 4", "", "[atoms]", *sections["atoms"], "", "[change_charges]"]
    for (index, name, atom_type, charge), q_line in zip(library, charges):
        branch = "shared" if name in q.backbone else ("mutant" if name.islower() else "wild_type")
        row = []
        for wild_on, mutant_on in switches:
            on = {"shared": True, "wild_type": wild_on, "mutant": mutant_on}[branch]
            row.append(q_line[1 + state] if branch == "shared" else (charge if on else "0.000"))
        lines.append(f"{index} {' '.join(row)}")
    lines += ["", "[atom_types]", *sections["atom_types"], "", "[change_atoms]"]
    for (index, name, atom_type, _), t_line in zip(library, types):
        branch = "shared" if name in q.backbone else ("mutant" if name.islower() else "wild_type")
        row = []
        for wild_on, mutant_on in switches:
            on = {"shared": True, "wild_type": wild_on, "mutant": mutant_on}[branch]
            row.append(t_line[1 + state] if branch == "shared" else (atom_type if on else "DUM"))
        lines.append(f"{index} {' '.join(row)}")
    if with_exclusions:
        lines += ["", "[excluded_pairs]"]
        lines += [" ".join(line.split()[:2] + ["1"] * 4) for line in sections["excluded_pairs"]]
    for kind in ("angle", "torsion"):
        lines += ["", f"[change_{kind}s]"]
        width = 3 if kind == "angle" else 4
        lines += [" ".join(line.split()[:width] + ["0"] * 4) for line in sections.get(f"change_{kind}s", [])]
    return "\n".join(lines) + "\n"


def nonbonded_probe(case: Case) -> dict[str, float]:
    """Step 3 in the engine: the A-B nonbonded cross term, with and without exclusions."""
    out = {}
    inputs = case.qresfep.inputfiles
    for label, exclusions in (("excluded", True), ("control", False)):
        name = f"probe_{label}"
        (inputs / f"{name}.fep").write_text(_probe_fep(case, exclusions))
        energies = run_qdyn(inputs, name, "hybrid.top", f"{name}.fep", 4)
        for term in NONBONDED:
            e = [s[term] for s in energies.q_states]
            out[f"{label}_{term}"] = e[0] - e[1] - e[2] + e[3]
    return out


def _pure_fep(case: Case, end: str, fep_lj: bool) -> str:
    """One-state FEP marking the mutated residue as Q-atoms, so its part is exact.

    With ``fep_lj`` the residue's Lennard-Jones parameters are taken from an
    ``[atom_types]`` section, as the hybrid's are. Q's topology stores LJ ``A``/``B``
    with two decimals (topo.f90 writes ``f8.2``) while FEP files carry the
    parameter file's four, so a residue whose LJ comes from a FEP file is not
    bit-identical to the same residue taken from the topology. Comparing the
    hybrid against the FEP-LJ pure endpoint isolates the hybrid construction; the
    topology-LJ run measures the precision artefact separately.
    """
    q = case.qresfep
    top = case.pure[end]
    residue = top.atoms
    atoms = [a for a in residue if a.resnum == case.hybrid_residue]
    lines = ["[FEP]", "states 1", "", "[atoms]"]
    lines += [f"{n} {a.index}" for n, a in enumerate(atoms, start=1)]
    if fep_lj:
        sections = read_fep_sections(q.inputfiles / "FEP1.fep")
        types = _residue_types(q.inputfiles / q.ff_lib_name)
        lines += ["", "[atom_types]", *sections["atom_types"], "", "[change_atoms]"]
        lines += [f"{n} {types[(a.resname, a.name)]}" for n, a in enumerate(atoms, start=1)]
    return "\n".join(lines) + "\n"


def restraint_energies(case: Case) -> list[tuple[str, float]]:
    """The deliberate WT-mutant distance restraints of production, at this geometry."""
    out = []
    for line in case.restraints:
        i, j, low, high, k, _ = line.split()
        r = float(np.linalg.norm(case.hybrid.coords[int(i) - 1] - case.hybrid.coords[int(j) - 1]))
        low, high, k = float(low), float(high), float(k)
        e = 0.5 * k * (r - high) ** 2 if r > high else (0.5 * k * (r - low) ** 2 if r < low else 0.0)
        out.append((f"{_label(case.hybrid, (int(i), int(j)))} r={r:.3f} flat<{high}", e))
    return out


def evaluate_case(case: Case) -> CaseResult:
    """Run every engine evaluation for a built case and compare."""
    inputs = case.qresfep.inputfiles
    hybrid_runs = {
        name: run_qdyn(inputs, f"hyb_{Path(name).stem}", "hybrid.top", name, 2)
        for name in ("FEP1.fep", "FEP2.fep")
    }
    ends = {}
    for end in ("wild_type", "mutant"):
        pure_runs = {}
        for label, fep_lj in (("fep_lj", True), ("top_lj", False)):
            name = f"pure_{end}_{label}"
            (inputs / f"{name}.fep").write_text(_pure_fep(case, end, fep_lj))
            pure_runs[label] = run_qdyn(inputs, name, f"{end}.top", f"{name}.fep", 1)
        fep, _ = case.stage_files[end]
        ends[end] = compare_end(case, end, hybrid_runs[fep], pure_runs["fep_lj"])
        fep_lj, top_lj = pure_runs["fep_lj"].total(0), pure_runs["top_lj"].total(0)
        ends[end].lj_precision = {t: fep_lj[t] - top_lj[t] for t in NONBONDED}

    # The state the two stages share must be the same Hamiltonian in both files.
    first, second = case.stage_files["wild_type"][0], case.stage_files["mutant"][0]
    a, b = hybrid_runs[first].total(1), hybrid_runs[second].total(0)
    gap = {t: a[t] - b[t] for t in TERMS}

    return CaseResult(
        case.mutation, ends, check_cross_terms(case), nonbonded_probe(case),
        unexcluded_cross_pairs(case), gap, restraint_energies(case),
    )


# ----------------------------------------------------------------------
# Report
# ----------------------------------------------------------------------


def format_result(result: CaseResult, case: Case) -> str:
    q = case.qresfep
    out = [f"=== {result.mutation}  ({q.hybrid_name}; reference peptide, gas phase) ==="]
    for end, res in result.ends.items():
        residue = q.wild_type if end == "wild_type" else q.mutant
        out.append(
            f"\n{end.replace('_', '-')} end: {res.fep} state {res.state}  vs  pure {residue}"
        )
        out.append(
            f"  {'term':<9}{'hybrid':>12}{'pure':>12}{'delta':>11}{'deliberate':>12}"
            f"{'unexpected':>12}{'residual':>10}"
        )
        for t in TERMS:
            out.append(
                f"  {t:<9}{res.hybrid[t]:12.4f}{res.pure[t]:12.4f}{res.delta[t]:11.4f}"
                f"{res.deliberate[t]:12.4f}{res.unexpected[t]:12.4f}{res.residual[t]:10.4f}"
            )
        for detail in ("internal", "anchoring"):
            ghosts = defaultdict(lambda: [0, 0.0])
            for n in res.notes:
                if n.category == "ghost" and n.detail == detail:
                    ghosts[n.kind][0] += 1
                    ghosts[n.kind][1] += n.energy
            out.append(
                f"  deliberate, ghost-branch {detail:<9}: "
                + (", ".join(f"{c} {k}s {e:.4f}" for k, (c, e) in ghosts.items()) or "none")
            )
        for n in res.discrepancies:
            out.append(f"  DISCREPANCY {n.category:<12}{n.kind:<9}{n.atoms:<22}{n.energy:9.4f}  {n.detail}")
        worst = max(res.python_check.values())
        out.append(
            f"  python bonded evaluator vs qdyn: max |diff| {worst:.4f} (log precision 0.01); "
            f"non-Q nonbonded identical: {res.solute_nonbonded_equal}"
        )
        out.append(
            "  'pure' takes the residue's LJ from FEP [atom_types] (4 d.p.), as the hybrid does; "
            f"with Q-topology LJ (2 d.p.) it differs by el {res.lj_precision['el']:.4f}, "
            f"vdW {res.lj_precision['vdW']:.4f}"
        )

    out.append("\nstep 3 (A-B nonbonded, 4-state inclusion-exclusion probe, no soft core):")
    p = result.probe
    out.append(
        f"  with QresFEP [excluded_pairs]: el {p['excluded_el']:.3e}  vdW {p['excluded_vdW']:.3e}"
        f"   | control without: el {p['control_el']:.3f}  vdW {p['control_vdW']:.3f}"
    )
    pairs = result.unexcluded_pairs or "none"
    out.append(f"  WT-only x mutant-only pairs not excluded (beyond 1-3): {pairs}")

    out.append("\nstep 4 (bonded terms spanning both branches):")
    by_status = defaultdict(list)
    for c in result.cross_terms:
        by_status[c.status].append(f"{c.kind} {c.atoms}")
    for status, items in by_status.items():
        out.append(f"  {status}: {len(items)}  ({'; '.join(items)})")

    gap = max(abs(v) for v in result.intermediate_gap.values())
    out.append(f"\nshared intermediate state, stage-1 end vs stage-2 start: max |diff| {gap:.2e}")
    out.append("restraints left out of the energy runs (production distance restraints WT-mutant):")
    for label, e in result.restraints:
        out.append(f"  {label}: {e:.4f}")
    if not result.restraints:
        out.append("  none")
    return "\n".join(out)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("mutations", nargs="*", default=list(DEFAULT_MUTATIONS))
    parser.add_argument("--structure", type=Path, default=DEFAULT_STRUCTURE)
    parser.add_argument("--chain", default="A")
    parser.add_argument(
        "--mutant-pdbs", type=Path, help="directory of <MUT><pos>.pdb; built with PyMOL if absent"
    )
    parser.add_argument("--workdir", type=Path, default=Path("endpoint_energy"))
    parser.add_argument("--flanks", default="A")
    args = parser.parse_args(argv)

    from ..qresfep import parse_mutation

    skipped = [m for m in args.mutations if involves_proline(m)]
    for mutation in skipped:
        print(f"=== {mutation}: skipped, proline mutations are not supported by QresFEP yet ===\n")
    args.mutations = [m for m in args.mutations if m not in skipped]
    mutant_dir = args.mutant_pdbs
    if mutant_dir is None:
        from ..resfep_setup import Mutation, build_mutant_residues

        mutant_dir = args.workdir.resolve() / "mutants"
        build_mutant_residues(
            args.structure, [Mutation.from_string(m, args.chain) for m in args.mutations], mutant_dir
        )

    failures = 0
    for mutation in args.mutations:
        _, position, mutant = parse_mutation(mutation)
        case = build_case(
            mutation, args.structure, args.chain, mutant_dir / f"{mutant}{position}.pdb",
            args.workdir, args.flanks,
        )
        result = evaluate_case(case)
        print(format_result(result, case), "\n", flush=True)
        failures += bool(
            any(r.discrepancies for r in result.ends.values()) or result.active_cross_terms
        )
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
