"""SMIRNOFF improper torsions written by ``OpenFF2Q`` must reproduce the OpenMM energy.

SMIRNOFF defines an improper as three torsions with the central atom first and the
other three atoms cyclically permuted, each with a third of the force constant.
``OpenFF2Q`` used to write one torsion per centre, with the central atom second and
the full force constant, which made every sp2 centre of a ligand roughly three times
stiffer out of plane than the force field defines.

The reference is the improper energy OpenMM computes for the system the OpenFF
toolkit builds. It is compared with (a) Q's improper function applied to the written
``.lib``/``.prm`` files and (b), when the binaries are compiled, the improper energy
qdyn reports for the topology qprep builds from those files.
"""

import itertools
import math
import re
import subprocess
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("openff.toolkit")
openmm = pytest.importorskip("openmm")

from openff.toolkit import ForceField, Molecule  # noqa: E402
from openff.units import unit  # noqa: E402
from openmm import unit as omm_unit  # noqa: E402

from QligFEP.openff2Q import OpenFF2Q, trefoil_impropers  # noqa: E402
from QligFEP.settings.settings import BIN, FF_DIR  # noqa: E402

FORCEFIELD = "openff-2.3.0.offxml"
#: Paracetamol: aromatic carbons, an amide carbon and nitrogen, and a hydroxyl hydrogen.
SMILES = "CC(=O)Nc1ccc(O)cc1"
#: Random displacement (A) taking every sp2 centre out of plane, so impropers carry energy.
DISTORTION = 0.10

engine_required = pytest.mark.skipif(
    not ((BIN / "qprep").exists() and (BIN / "qdyn").exists()),
    reason="qprep/qdyn binaries not compiled (cd src/q6 && make all)",
)


@pytest.fixture(scope="module")
def ligand(tmp_path_factory):
    """Ligand files written by OpenFF2Q for a distorted paracetamol, without charge assignment."""
    workdir = tmp_path_factory.mktemp("openff_impropers")
    molecule = Molecule.from_smiles(SMILES)
    molecule.generate_conformers(n_conformers=1)
    coordinates = molecule.conformers[0].m_as(unit.angstrom)
    coordinates = coordinates + np.random.default_rng(7).normal(0.0, DISTORTION, coordinates.shape)
    molecule._conformers = [unit.Quantity(coordinates, unit.angstrom)]
    molecule.name = "lig"
    molecule.to_file(str(workdir / "lig.sdf"), file_format="sdf")

    converter = OpenFF2Q(str(workdir / "lig.sdf"), nagl=False, forcefield=FORCEFIELD)
    # Charges do not enter the improper energy; skip the (slow, optional) charge models.
    converter._assign_charge = lambda mol: np.zeros(mol.n_atoms)
    converter.process_ligands()
    converter.write_ligand_files()
    name = converter.lig_names[0]
    return {
        "dir": workdir,
        "name": name,
        "molecule": converter[name],
        "labels": converter.parameters[name]["ImproperTorsions"],
    }


def _pdb_coordinates(pdb_path: Path) -> np.ndarray:
    """Coordinates (A) as qprep reads them: three decimals from the PDB file."""
    return np.array(
        [
            [float(line[30:38]), float(line[38:46]), float(line[46:54])]
            for line in pdb_path.read_text().splitlines()
            if line.startswith(("ATOM", "HETATM"))
        ]
    )


def _section(path: Path, header: str) -> list[list[str]]:
    """Whitespace-split data lines of one ``[section]`` of a Q library or parameter file."""
    rows, inside = [], False
    for line in path.read_text().splitlines():
        stripped = line.split("!")[0].strip()
        if stripped.startswith("["):
            inside = stripped.replace(" ", "") == header
            continue
        if inside and stripped and not stripped.startswith(("*", "#", "{")):
            rows.append(stripped.split())
    return rows


def _dihedral(x: np.ndarray, i: int, j: int, k: int, l: int) -> float:  # noqa: E741
    """Dihedral i-j-k-l as in Q's improper2 (md.f90): angle between planes ijk and jkl."""
    rji, rjk, rkl = x[i] - x[j], x[k] - x[j], x[l] - x[k]
    normal_j, normal_k = np.cross(rji, rjk), np.cross(rjk, rkl)
    cosine = normal_j @ normal_k / (np.linalg.norm(normal_j) * np.linalg.norm(normal_k))
    return math.acos(max(-1.0, min(1.0, cosine)))


def _q_improper_energy(ligand) -> tuple[float, list[tuple[int, int, int, int]]]:
    """Energy (kcal/mol) Q assigns to the written files: sum of k*(1 + cos(2*phi - phase))."""
    lib, prm = ligand["dir"] / f"{ligand['name']}.lib", ligand["dir"] / f"{ligand['name']}.prm"
    atoms = {row[1]: (int(row[0]) - 1, row[2]) for row in _section(lib, "[atoms]")}
    # qprep takes the first parameter line whose four types match in any order (prep.f90 impcode).
    parameters = {
        tuple(sorted(row[:4])): (float(row[4]), math.radians(float(row[5])))
        for row in _section(prm, "[impropers]")
    }
    x = _pdb_coordinates(ligand["dir"] / f"{ligand['name']}.pdb")
    energy, torsions = 0.0, []
    for names in _section(lib, "[impropers]"):
        indices = tuple(atoms[name][0] for name in names)
        k, phase = parameters[tuple(sorted(atoms[name][1] for name in names))]
        energy += k * (1.0 + math.cos(2.0 * _dihedral(x, *indices) - phase))
        torsions.append(indices)
    return energy, torsions


def _openmm_improper_energy(ligand) -> tuple[float, int]:
    """Improper energy (kcal/mol) of the OpenMM system built by the OpenFF toolkit."""
    molecule = Molecule(ligand["molecule"])
    molecule.partial_charges = unit.Quantity(np.zeros(molecule.n_atoms), unit.elementary_charge)
    system = ForceField(FORCEFIELD).create_openmm_system(
        molecule.to_topology(), charge_from_molecules=[molecule]
    )
    bonded = {
        atom.molecule_atom_index: {other.molecule_atom_index for other in atom.bonded_atoms}
        for atom in molecule.atoms
    }
    torsion_force = next(f for f in system.getForces() if isinstance(f, openmm.PeriodicTorsionForce))
    impropers = openmm.PeriodicTorsionForce()
    for index in range(torsion_force.getNumTorsions()):
        *quartet, periodicity, phase, k = torsion_force.getTorsionParameters(index)
        # An improper has one atom bonded to the other three; a proper torsion is a chain.
        if any(all(other in bonded[atom] for other in quartet if other != atom) for atom in quartet):
            impropers.addTorsion(*quartet, periodicity, phase, k)

    only_impropers = openmm.System()
    for index in range(system.getNumParticles()):
        only_impropers.addParticle(system.getParticleMass(index))
    only_impropers.addForce(impropers)
    context = openmm.Context(
        only_impropers,
        openmm.VerletIntegrator(0.001),
        openmm.Platform.getPlatformByName("Reference"),
    )
    coordinates = _pdb_coordinates(ligand["dir"] / f"{ligand['name']}.pdb")
    context.setPositions(coordinates * omm_unit.angstrom)
    energy = context.getState(getEnergy=True).getPotentialEnergy()
    return energy.value_in_unit(omm_unit.kilocalorie_per_mole), impropers.getNumTorsions()


def test_trefoil_puts_the_central_atom_first():
    """(a, central, b, c) expands to the central atom first and the others cyclically permuted."""
    assert trefoil_impropers((10, 20, 30, 40)) == [(20, 10, 30, 40), (20, 30, 40, 10), (20, 40, 10, 30)]


def test_library_lists_three_torsions_per_centre(ligand):
    _, torsions = _q_improper_energy(ligand)
    assert len(ligand["labels"]) == 8, "paracetamol has eight trivalent sp2 centres"
    assert len(torsions) == 3 * len(ligand["labels"])
    expected = itertools.chain.from_iterable(trefoil_impropers(key) for key in ligand["labels"])
    assert sorted(torsions) == sorted(expected)


def test_parameter_file_holds_a_third_of_the_force_constant(ligand):
    rows = _section(ligand["dir"] / f"{ligand['name']}.prm", "[impropers]")
    written = sorted(float(row[4]) for row in rows)
    expected = sorted(p.k[0].m_as(unit.kilocalorie_per_mole) / 3 for p in ligand["labels"].values())
    assert written == pytest.approx(expected, abs=5e-5)


def test_written_files_reproduce_the_openmm_improper_energy(ligand):
    reference, n_reference = _openmm_improper_energy(ligand)
    energy, torsions = _q_improper_energy(ligand)
    assert n_reference == len(torsions)
    assert reference > 1.0, "the distorted geometry should carry improper energy"
    # Force constants are written to 4 decimals; the previous single-torsion form is off by >2x.
    assert energy == pytest.approx(reference, rel=1e-3)


def test_lennard_jones_parameters_keep_their_precision(ligand):
    """Epsilon is not rounded to three decimals: the hydroxyl hydrogen keeps its small well."""
    rows = _section(ligand["dir"] / f"{ligand['name']}.prm", "[atom_types]")
    labels = ForceField(FORCEFIELD).label_molecules(ligand["molecule"].to_topology())[0]["vdW"]
    assert len(rows) == ligand["molecule"].n_atoms
    for row, parameter in zip(rows, labels.values()):
        epsilon = parameter.epsilon.m_as(unit.kilocalorie_per_mole)
        assert float(row[1]) == pytest.approx(parameter.rmin_half.m_as(unit.angstrom), abs=5e-5)
        assert float(row[3]) == pytest.approx(epsilon, abs=5e-8)
        assert float(row[5]) == pytest.approx(epsilon / 2, abs=5e-8)
    assert 0.0 < min(float(row[3]) for row in rows) < 1e-3


def _merge_with_amber(ligand_prm: Path, merged: Path) -> None:
    """Insert the ligand parameters into AMBER14sb.prm, after its ligand marker lines."""
    blocks, current = {}, None
    for line in ligand_prm.read_text().splitlines(keepends=True):
        if line.startswith("! Ligand"):
            current = line.strip()
            blocks[current] = []
        elif line.lower().startswith("! end ligand"):
            current = None
        elif current is not None:
            blocks[current].append(line)
    with merged.open("w") as out:
        for line in (FF_DIR / "AMBER14sb.prm").read_text().splitlines(keepends=True):
            out.write(line)
            out.writelines(blocks.get(line.strip(), []))


@engine_required
def test_qdyn_reports_the_openmm_improper_energy(ligand):
    """qprep builds a vacuum topology from the written files and qdyn evaluates it."""
    workdir, name = ligand["dir"], ligand["name"]
    _merge_with_amber(workdir / f"{name}.prm", workdir / "merged.prm")
    centre = " ".join(f"{value:.3f}" for value in _pdb_coordinates(workdir / f"{name}.pdb").mean(axis=0))
    (workdir / "qprep.inp").write_text(
        f"rl {FF_DIR / 'AMBER14sb.lib'}\nrl {name}.lib\nrprm merged.prm\nrp {name}.pdb\n"
        f"boundary 1 {centre} 20\nmaketop lig\nwritetop lig.top\nq\n"
    )
    with (workdir / "qprep.inp").open() as stdin:
        qprep = subprocess.run(
            [str(BIN / "qprep")], stdin=stdin, cwd=workdir, text=True, capture_output=True, timeout=120
        )
    assert (workdir / "lig.top").exists(), qprep.stdout[-3000:]
    assert "ERROR" not in qprep.stdout, qprep.stdout[-3000:]

    (workdir / "sp.inp").write_text(
        "[MD]\nsteps 1\nstepsize 0.001\ntemperature 1\nbath_coupling 1\ninitial_temperature 1\n"
        "random_seed 1\nshake_solvent off\nshake_hydrogens off\nshake_solute off\nlrf off\n\n"
        "[cut-offs]\nsolute_solute 99\nsolute_solvent 99\nsolvent_solvent 99\nq_atom 99\n\n"
        "[intervals]\nnon_bond 1\noutput 1\nenergy 0\ntrajectory 0\n\n"
        "[files]\ntopology lig.top\nfinal sp.re\n"
    )
    qdyn = subprocess.run(
        [str(BIN / "qdyn"), "sp.inp"], cwd=workdir, text=True, capture_output=True, timeout=120
    )
    log = qdyn.stdout + qdyn.stderr
    assert "terminated normally" in log, log[-3000:]
    # Energy summary at step 0; columns: el vdW bond angle torsion improper.
    summary = log.split("Energy summary at step      0")[1]
    improper = float(re.search(r"^solute\s+(.*)$", summary, re.MULTILINE).group(1).split()[5])

    reference, _ = _openmm_improper_energy(ligand)
    # The log has two decimals.
    assert improper == pytest.approx(reference, abs=0.02)


def test_failed_charge_assignment_stops_the_conversion(monkeypatch):
    """A ligand whose charges cannot be assigned must not be written with missing charges."""

    def fail(self, *args, **kwargs):
        raise ValueError("no charge model for this molecule")

    monkeypatch.setattr(Molecule, "assign_partial_charges", fail)
    converter = OpenFF2Q.__new__(OpenFF2Q)
    converter.nagl, converter.nagl_partial_charg_str = None, None
    molecule = Molecule.from_smiles("CO")
    molecule.name = "methanol"
    with pytest.raises(RuntimeError, match="am1bcc partial charges to ligand 'methanol'"):
        converter._assign_charge(molecule)
