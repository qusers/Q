"""Unit and integration tests for --hybrid-topology with --charge-method coalchemical_water.

Compatible with both ``python -m unittest`` and ``pytest``.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from QligFEP.CLI import setupFEP
from QligFEP.CLI.qligfep_cli import main as qligfep_main
from QligFEP.pdb_utils import read_pdb_to_dataframe, rm_HOH_clash_NN
from QligFEP.qligfep import COUNTER_WATER_RESNAME, QligFEP
from QligFEP.settings.settings import BIN

TYK2_RES = Path(__file__).parent / "resources" / "tyk2_ejm_31_ejm_45"
WATER_PDB = Path(__file__).parents[2] / "tutorials" / "Tyk2" / "setupFEP" / "water.pdb"


def _shift_lib_charge(src: Path, dst: Path, delta_q: float) -> None:
    """Copy a ligand .lib file, adding ``delta_q`` to atom 1's partial charge."""
    lines = src.read_text().splitlines()
    out = []
    in_atoms = False
    shifted = False
    for line in lines:
        s = line.strip()
        if s.startswith("[") and s.endswith("]"):
            in_atoms = s.lower() == "[atoms]"
            out.append(line)
            continue
        if in_atoms and not shifted and s and not s.startswith(("!", "*")):
            parts = s.split()
            new_q = float(parts[3]) + delta_q
            out.append(f"{int(parts[0]):>4d}   {parts[1]:<10s}{parts[2]:<15s}{new_q:8.4f}")
            shifted = True
            continue
        out.append(line)
    assert shifted, f"No atom found in {src}"
    dst.write_text("\n".join(out) + "\n")


def _parse_fep_sections(text: str) -> dict[str, list[list[str]]]:
    sections: dict[str, list[list[str]]] = {}
    cur = None
    for raw in text.splitlines():
        line = raw.split("!")[0].strip()
        if not line:
            continue
        if line.startswith("[") and line.endswith("]"):
            cur = line[1:-1].strip().lower()
            sections.setdefault(cur, [])
        elif cur is not None:
            sections[cur].append(line.split())
    return sections


def _parse_inp_section(text: str, section_name: str) -> list[str]:
    target = f"[{section_name.lower()}]"
    out = []
    active = False
    for raw in text.splitlines():
        s = raw.strip()
        if s.startswith("[") and s.endswith("]"):
            active = s.lower() == target
            continue
        if active and s and not s.startswith(("!", "#")):
            out.append(s)
    return out


def _make_cli_args(
    lig1: str,
    lig2: str,
    system: str,
    charge_method: str,
    softcore_method: str = "gapsys",
    neq: bool = False,
) -> argparse.Namespace:
    return argparse.Namespace(
        lig1=lig1,
        lig2=lig2,
        FF="AMBER14sb",
        system=system,
        cluster="LOCAL",
        sphereradius="25",
        cysbond="none",
        start="0.5",
        temperature="298",
        replicates="2",
        sampling="sigmoidal",
        timestep="2fs",
        to_clean=None,
        water_thresh=1.4,
        dr_force=0.5,
        random_state=42,
        wath_ligand_only=False,
        neq=neq,
        neq_reps=5,
        neq_steps=50000,
        neq_eq_steps=1000,
        neq_relax_steps=5000,
        neq_L=8.0,
        neq_schedule="sigmoidal",
        softcore_method=softcore_method,
        charge_method=charge_method,
        protein_charge=None,
        restraint_method="heavyatom_p",
        windows=4,
        log="error",
        minimize=False,
        production=False,
        hybrid_topology=True,
        hybrid_max_distance=None,
        hybrid_bond_changes=False,
    )


class TestHybridCoalchemicalWaterGuards(unittest.TestCase):
    """Guard and validation checks for hybrid topology + charge_method."""

    def _stage_pair(self, workdir: Path, q1: int, q2: int) -> tuple[str, str]:
        lig1, lig2 = "ejm_31", "ejm_45"
        for lig, dq in ((lig1, q1), (lig2, q2)):
            _shift_lib_charge(TYK2_RES / f"{lig}.lib", workdir / f"{lig}.lib", float(dq))
            for ext in (".prm", ".pdb", ".sdf"):
                shutil.copy(TYK2_RES / f"{lig}{ext}", workdir / f"{lig}{ext}")
        return lig1, lig2

    def test_ion_match_rejected_on_charge_changing_hybrid_edge(self):
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            lig1, lig2 = self._stage_pair(wd, q1=1, q2=2)
            cwd = os.getcwd()
            try:
                os.chdir(wd)
                run = QligFEP(
                    lig1=lig1,
                    lig2=lig2,
                    FF="AMBER14sb",
                    system="water",
                    cluster="LOCAL",
                    charge_method="ion_match",
                    hybrid_topology=True,
                )
                writedir = run.makedir()
                with self.assertRaises(NotImplementedError) as ctx:
                    run.setup_hybrid_topology(writedir + "/inputfiles")
                self.assertIn("coalchemical_water", str(ctx.exception))
                self.assertIn("ion_match", str(ctx.exception))
            finally:
                os.chdir(cwd)

    def test_invalid_charge_method_rejected(self):
        with self.assertRaises(ValueError):
            QligFEP(
                lig1="ejm_31",
                lig2="ejm_45",
                FF="AMBER14sb",
                system="water",
                cluster="LOCAL",
                charge_method="counterion",
                hybrid_topology=True,
            )

    def test_coalchemical_water_allowed_on_charge_changing_hybrid_setup(self):
        for q1, q2 in ((1, 2), (2, 1)):
            with self.subTest(q1=q1, q2=q2), tempfile.TemporaryDirectory() as td:
                wd = Path(td)
                lig1, lig2 = self._stage_pair(wd, q1=q1, q2=q2)
                cwd = os.getcwd()
                try:
                    os.chdir(wd)
                    run = QligFEP(
                        lig1=lig1,
                        lig2=lig2,
                        FF="AMBER14sb",
                        system="water",
                        cluster="LOCAL",
                        charge_method="coalchemical_water",
                        hybrid_topology=True,
                    )
                    inputdir = run.makedir() + "/inputfiles"
                    run.setup_hybrid_topology(inputdir)
                    self.assertEqual(run.charge_lig1, q1)
                    self.assertEqual(run.charge_lig2, q2)
                    self.assertFalse(run.same_charge)
                    n_cw = run.place_counter_water(inputdir)
                    self.assertEqual(n_cw, 1)
                    self.assertEqual(run.ion_type, "CHL")
                    self.assertEqual(len(run.counter_water_atoms), 1)
                finally:
                    os.chdir(cwd)

    def test_setupfep_water_only_coalchemical_water_does_not_require_protein_leg(self):
        """setupFEP --water_only -cm coalchemical_water must not fail looking for 2.protein/qprep.out."""
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            mapping = {
                "nodes": ["ejm_31", "ejm_45"],
                "edges": [{"from": "ejm_31", "to": "ejm_45", "same_charge": False}],
            }
            (wd / "mapping.json").write_text(json.dumps(mapping))
            args = argparse.Namespace(
                FF="AMBER14sb",
                cluster="LOCAL",
                sphereradius="25",
                cysbond="none",
                start="0.5",
                temperature="298",
                replicates="2",
                sampling="sigmoidal",
                timestep="2fs",
                to_clean=None,
                water_thresh=1.4,
                dr_force=0.5,
                random_state=42,
                wath_ligand_only=False,
                neq=False,
                neq_reps=5,
                neq_steps=50000,
                neq_eq_steps=1000,
                neq_relax_steps=5000,
                neq_L=8.0,
                neq_schedule="sigmoidal",
                softcore_method="gapsys",
                charge_method="coalchemical_water",
                restraint_method="heavyatom_p",
                windows=4,
                log="error",
                minimize=False,
                production=False,
                hybrid_topology=True,
                hybrid_max_distance=None,
                hybrid_bond_changes=False,
                protein_only=False,
                water_only=True,
                json_map=wd / "mapping.json",
            )
            calls: list[str] = []

            def fake_system(cmd: str) -> int:
                calls.append(cmd)
                (wd / "FEP_ejm_31_ejm_45").mkdir(exist_ok=True)
                return 0

            cwd = os.getcwd()
            try:
                os.chdir(wd)
                with mock.patch("QligFEP.CLI.setupFEP.os.system", side_effect=fake_system):
                    setupFEP.main(args)
            finally:
                os.chdir(cwd)

            self.assertEqual(len(calls), 1)
            self.assertIn("-cm coalchemical_water", calls[0])
            self.assertIn("-ht", calls[0])
            self.assertNotIn("-pq", calls[0])


@unittest.skipUnless((BIN / "qprep").exists(), "qprep binary not available")
class TestHybridCoalchemicalWaterEndToEnd(unittest.TestCase):
    """Full end-to-end qligfep_cli runs (including qprep) for +1 -> +2 and +2 -> +1."""

    def _run_end_to_end(self, q1: int, q2: int, system: str, add_structural_chl: bool = False):
        lig1, lig2 = "ejm_31", "ejm_45"
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            for lig, dq in ((lig1, q1), (lig2, q2)):
                _shift_lib_charge(TYK2_RES / f"{lig}.lib", wd / f"{lig}.lib", float(dq))
                for ext in (".prm", ".pdb", ".sdf"):
                    shutil.copy(TYK2_RES / f"{lig}{ext}", wd / f"{lig}{ext}")
            shutil.copy(WATER_PDB, wd / "water.pdb")
            if system == "protein":
                prot_text = (TYK2_RES / "protein_neutralized.pdb").read_text()
                if add_structural_chl:
                    # Insert a structural CHL ion far from the ligand to ensure CWT wall restraints
                    # do not accidentally sweep across protein atoms.
                    lines = prot_text.splitlines()
                    last_atom = next(ln for ln in reversed(lines) if ln.startswith(("ATOM", "HETATM")))
                    serial = int(last_atom[6:11]) + 1
                    resseq = int(last_atom[22:26]) + 1
                    chl_line = (
                        f"ATOM  {serial:5d}  CHL CHL  {resseq:4d}    "
                        f"  30.000  30.000  30.000  1.00  0.00          CL  "
                    )
                    prot_text = prot_text.rstrip("\n") + "\n" + chl_line + "\n"
                (wd / "protein.pdb").write_text(prot_text)

            args = _make_cli_args(
                lig1=lig1,
                lig2=lig2,
                system=system,
                charge_method="coalchemical_water",
                softcore_method="gapsys",
            )
            cwd = os.getcwd()
            try:
                os.chdir(wd)
                qligfep_main(args)
            finally:
                os.chdir(cwd)

            inp = wd / f"FEP_{lig1}_{lig2}" / "inputfiles"
            self._verify_outputs(inp, lig1, lig2, q1, q2, system)

    def _verify_outputs(self, inp: Path, lig1: str, lig2: str, q1: int, q2: int, system: str):
        # 1. qprep succeeded and created topology + top_p.pdb
        qprep_out = (inp / "qprep.out").read_text()
        self.assertTrue((inp / "dualtop.top").exists(), "dualtop.top not created")
        self.assertNotIn("ERROR", qprep_out)
        self.assertNotIn("Abnormal termination", qprep_out)

        top_df = read_pdb_to_dataframe(inp / "top_p.pdb")
        lig_df = top_df[top_df["residue_name"] == "LIG"].sort_values("atom_serial_number")
        cwt_df = top_df[top_df["residue_name"] == COUNTER_WATER_RESNAME].sort_values("atom_serial_number")
        mapping = json.loads((inp / "hybrid_mapping.json").read_text())
        n_hyb = len(mapping["atoms"])
        n_cwt = abs(q1 - q2)

        self.assertEqual(len(lig_df), n_hyb)
        self.assertEqual(len(cwt_df), 3 * n_cwt)
        lig_serials = lig_df["atom_serial_number"].astype(int).tolist()
        cwt_serials = cwt_df["atom_serial_number"].astype(int).tolist()
        self.assertEqual(lig_serials, list(range(lig_serials[0], lig_serials[0] + n_hyb)))
        self.assertEqual(cwt_serials, list(range(cwt_serials[0], cwt_serials[0] + 3 * n_cwt)))
        if system == "water":
            self.assertEqual(lig_serials[0], 1)
        else:
            self.assertGreater(lig_serials[0], 1)

        # 2. FEP1.fep: [atoms], [change_charges], [atom_types], [softcore], [change_atoms], bonded sections
        fep_text = (inp / "FEP1.fep").read_text()
        sec = _parse_fep_sections(fep_text)

        # [atoms]: hybrid ligand Q-atoms followed by 3*n_cwt CWT Q-atoms
        atoms_rows = sec["atoms"]
        self.assertEqual(len(atoms_rows), n_hyb + 3 * n_cwt)
        self.assertEqual([int(r[0]) for r in atoms_rows], list(range(1, n_hyb + 3 * n_cwt + 1)))
        self.assertEqual([int(r[1]) for r in atoms_rows[:n_hyb]], lig_serials)
        self.assertEqual([int(r[1]) for r in atoms_rows[n_hyb:]], cwt_serials)

        # [change_charges]: exact net charge conservation across both states
        chg_rows = sec["change_charges"]
        self.assertEqual(len(chg_rows), n_hyb + 3 * n_cwt)
        lig_q_s1 = sum(float(r[1]) for r in chg_rows[:n_hyb])
        lig_q_s2 = sum(float(r[2]) for r in chg_rows[:n_hyb])
        tot_q_s1 = sum(float(r[1]) for r in chg_rows)
        tot_q_s2 = sum(float(r[2]) for r in chg_rows)
        self.assertAlmostEqual(lig_q_s1, float(q1), places=3)
        self.assertAlmostEqual(lig_q_s2, float(q2), places=3)
        expected_net = float(min(q1, q2, key=abs)) if abs(q1) != abs(q2) else float(q2)
        self.assertAlmostEqual(tot_q_s1, expected_net, places=3)
        self.assertAlmostEqual(tot_q_s2, expected_net, places=3)
        self.assertAlmostEqual(tot_q_s1, tot_q_s2, places=4)

        # [atom_types]: contains OW, HW, ion_type, DUM, and all types referenced in [change_atoms]
        expected_ion = "SOD" if (q1 < 0 or q2 < 0) and (q1 <= 0 and q2 <= 0) else "CHL"
        defined_types = {r[0] for r in sec["atom_types"]}
        self.assertTrue({"OW", "HW", expected_ion, "DUM"}.issubset(defined_types))
        used_types = {t for r in sec["change_atoms"] for t in (r[1], r[2])}
        self.assertTrue(used_types.issubset(defined_types))

        # [change_atoms]: verify CWT swap direction for +1 -> +2, +2 -> +1, and 0 -> -1
        cwt_types = [(r[1], r[2]) for r in sec["change_atoms"][n_hyb:]]
        if q1 == 1 and q2 == 2:
            # State 1 (+1): real water; State 2 (+2): CHL ion
            self.assertEqual(cwt_types, [("OW", "CHL"), ("HW", "DUM"), ("HW", "DUM")])
        elif q1 == 2 and q2 == 1:
            # State 1 (+2): CHL ion; State 2 (+1): real water
            self.assertEqual(cwt_types, [("CHL", "OW"), ("DUM", "HW"), ("DUM", "HW")])
        elif q1 == 0 and q2 == -1:
            # State 1 (0): real water; State 2 (-1): SOD ion
            self.assertEqual(cwt_types, [("OW", "SOD"), ("HW", "DUM"), ("HW", "DUM")])

        # [softcore]: 0 0 on CWT; non-zero on unique ligand atoms, 0 0 on core
        sc_rows = sec["softcore"]
        self.assertEqual(len(sc_rows), n_hyb + 3 * n_cwt)
        for r in sc_rows[n_hyb:]:
            self.assertEqual((r[1], r[2]), ("0", "0"))
        for atom_rec, sc_row in zip(mapping["atoms"], sc_rows[:n_hyb]):
            if atom_rec["class"] == "core":
                self.assertEqual((sc_row[1], sc_row[2]), ("0", "0"))
            elif atom_rec["class"].startswith("unique_"):
                self.assertNotEqual((sc_row[1], sc_row[2]), ("0", "0"))

        # Bonded/excluded sections reference only hybrid ligand topology indices (never CWT)
        lig_serial_set = set(lig_serials)
        cwt_serial_set = set(cwt_serials)
        for key, n_atoms in (
            ("change_bonds", 2),
            ("change_angles", 3),
            ("change_torsions", 4),
            ("change_impropers", 4),
            ("shake_constraints", 2),
            ("excluded_pairs", 2),
        ):
            for row in sec.get(key, []):
                idxs = {int(x) for x in row[:n_atoms]}
                self.assertTrue(idxs.issubset(lig_serial_set), f"{key} referenced non-ligand atoms {idxs}")
                self.assertFalse(idxs & cwt_serial_set, f"{key} touched CWT atoms {idxs}")

        # 3. MD input files: sequence_restraints & wall_restraints
        cwt_o = cwt_serials[0]
        lig_start, lig_end = lig_serials[0], lig_serials[-1]

        # eq1.inp: ligand restrained (10.0, to_center=0) + CWT oxygen pinned (1.0, to_center=0)
        eq1 = (inp / "eq1.inp").read_text()
        eq1_seq = _parse_inp_section(eq1, "sequence_restraints")
        self.assertEqual(len(eq1_seq), 2)
        self.assertEqual(eq1_seq[0].split()[:2], [str(lig_start), str(lig_end)])
        self.assertEqual(eq1_seq[1].split()[:2], [str(cwt_o), str(cwt_o)])

        # md_0500_0500.inp: water has ligand to_center=1 + CWT O pin; protein has ONLY CWT O pin
        md = (inp / "md_0500_0500.inp").read_text()
        md_seq = _parse_inp_section(md, "sequence_restraints")
        if system == "water":
            self.assertEqual(len(md_seq), 2)
            self.assertEqual(md_seq[0].split()[:2], [str(lig_start), str(lig_end)])
            self.assertEqual(md_seq[0].split()[-1], "1")  # to_center=1 for ligand only
            self.assertEqual(md_seq[1].split()[:2], [str(cwt_o), str(cwt_o)])
            self.assertEqual(md_seq[1].split()[-1], "0")  # CWT pinned in place, not to_center
        else:
            self.assertEqual(len(md_seq), 1)
            self.assertEqual(md_seq[0].split()[:2], [str(cwt_o), str(cwt_o)])
            self.assertEqual(md_seq[0].split()[-1], "0")

        # wall_restraints: covers ONLY CWT serial range (not ligand, not protein)
        md_wall = _parse_inp_section(md, "wall_restraints")
        self.assertEqual(len(md_wall), 1)
        self.assertEqual(md_wall[0].split()[:2], [str(cwt_serials[0]), str(cwt_serials[-1])])
        self.assertEqual(float(md_wall[0].split()[2]), 20.0)

        # No inter-ligand distance restraints in hybrid topology
        self.assertEqual(_parse_inp_section(md, "distance_restraints"), [])

    def test_water_leg_plus1_to_plus2(self):
        self._run_end_to_end(q1=1, q2=2, system="water")

    def test_water_leg_plus2_to_plus1(self):
        self._run_end_to_end(q1=2, q2=1, system="water")

    def test_protein_leg_plus1_to_plus2(self):
        self._run_end_to_end(q1=1, q2=2, system="protein")

    def test_protein_leg_plus2_to_plus1_with_structural_chl(self):
        self._run_end_to_end(q1=2, q2=1, system="protein", add_structural_chl=True)

    def test_water_leg_zero_to_minus1_uses_sod(self):
        self._run_end_to_end(q1=0, q2=-1, system="water")

    def test_neq_hybrid_coalchemical_water_restraints(self):
        """NEQ mode also preserves CWT oxygen sequence restraints and wall restraints."""
        lig1, lig2 = "ejm_31", "ejm_45"
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            for lig, dq in ((lig1, 1), (lig2, 2)):
                _shift_lib_charge(TYK2_RES / f"{lig}.lib", wd / f"{lig}.lib", float(dq))
                for ext in (".prm", ".pdb", ".sdf"):
                    shutil.copy(TYK2_RES / f"{lig}{ext}", wd / f"{lig}{ext}")
            shutil.copy(WATER_PDB, wd / "water.pdb")

            args = _make_cli_args(
                lig1=lig1,
                lig2=lig2,
                system="water",
                charge_method="coalchemical_water",
                neq=True,
            )
            args.cluster = "TETRA"
            cwd = os.getcwd()
            try:
                os.chdir(wd)
                qligfep_main(args)
            finally:
                os.chdir(cwd)

            inp = wd / f"FEP_{lig1}_{lig2}" / "inputfiles"
            top_df = read_pdb_to_dataframe(inp / "top_p.pdb")
            cwt_serials = (
                top_df[top_df["residue_name"] == COUNTER_WATER_RESNAME]["atom_serial_number"]
                .astype(int)
                .sort_values()
                .tolist()
            )
            self.assertEqual(len(cwt_serials), 3)
            cwt_o = cwt_serials[0]
            for fname in ("eq1.inp", "relax_0.inp", "eq6_0.inp", "neq_0.inp"):
                text = (inp / fname).read_text()
                seq = _parse_inp_section(text, "sequence_restraints")
                wall = _parse_inp_section(text, "wall_restraints")
                self.assertTrue(
                    any(line.split()[:2] == [str(cwt_o), str(cwt_o)] for line in seq),
                    f"{fname} missing CWT oxygen restraint: {seq}",
                )
                self.assertEqual(len(wall), 1, f"{fname} missing wall_restraints")
                self.assertEqual(wall[0].split()[:2], [str(cwt_serials[0]), str(cwt_serials[-1])])

    def test_rm_hoh_clash_ligand_only_clears_cwt_overlap(self):
        """With ligand_only=True, solvent HOH clashing with CWT oxygen is removed."""
        import pandas as pd

        query = pd.DataFrame(
            [
                ("ATOM", 1, "O", "", "HOH", "", 1, "", 10.0, 0.0, 0.0, 1.0, 0.0, "", "O", ""),
                ("ATOM", 2, "H1", "", "HOH", "", 1, "", 10.9, 0.0, 0.0, 1.0, 0.0, "", "H", ""),
                ("ATOM", 3, "H2", "", "HOH", "", 1, "", 9.7, 0.9, 0.0, 1.0, 0.0, "", "H", ""),
                ("ATOM", 4, "O", "", "HOH", "", 2, "", 25.0, 0.0, 0.0, 1.0, 0.0, "", "O", ""),
                ("ATOM", 5, "H1", "", "HOH", "", 2, "", 25.9, 0.0, 0.0, 1.0, 0.0, "", "H", ""),
                ("ATOM", 6, "H2", "", "HOH", "", 2, "", 24.7, 0.9, 0.0, 1.0, 0.0, "", "H", ""),
            ],
            columns=[
                "record_type", "atom_serial_number", "atom_name", "alt_loc", "residue_name",
                "chain_id", "residue_seq_number", "insertion_code", "x", "y", "z",
                "occupancy", "temp_factor", "segment_id", "element_symbol", "charge",
            ],
        )
        target = pd.DataFrame(
            [
                ("ATOM", 1, "C1", "", "LIG", "", 1, "", 0.0, 0.0, 0.0, 1.0, 0.0, "", "C", ""),
                ("ATOM", 2, "O", "", "CWT", "", 2, "", 10.2, 0.0, 0.0, 1.0, 0.0, "", "O", ""),
                ("ATOM", 3, "H1", "", "CWT", "", 2, "", 11.1, 0.0, 0.0, 1.0, 0.0, "", "H", ""),
            ],
            columns=query.columns,
        )
        kept, n_removed = rm_HOH_clash_NN(query, target, th=1.4, heavy_only=True, ligand_only=True)
        self.assertEqual(n_removed, 1)
        self.assertEqual(kept["residue_seq_number"].nunique(), 1)

    def test_same_charge_hybrid_with_coalchemical_water_places_no_cwt(self):
        lig1, lig2 = "ejm_31", "ejm_45"
        with tempfile.TemporaryDirectory() as td:
            wd = Path(td)
            for lig in (lig1, lig2):
                _shift_lib_charge(TYK2_RES / f"{lig}.lib", wd / f"{lig}.lib", 1.0)
                for ext in (".prm", ".pdb", ".sdf"):
                    shutil.copy(TYK2_RES / f"{lig}{ext}", wd / f"{lig}{ext}")
            shutil.copy(WATER_PDB, wd / "water.pdb")

            args = _make_cli_args(
                lig1=lig1,
                lig2=lig2,
                system="water",
                charge_method="coalchemical_water",
            )
            cwd = os.getcwd()
            try:
                os.chdir(wd)
                qligfep_main(args)
            finally:
                os.chdir(cwd)

            inp = wd / f"FEP_{lig1}_{lig2}" / "inputfiles"
            top_df = read_pdb_to_dataframe(inp / "top_p.pdb")
            self.assertEqual(len(top_df[top_df["residue_name"] == COUNTER_WATER_RESNAME]), 0)
            md = (inp / "md_0500_0500.inp").read_text()
            self.assertEqual(_parse_inp_section(md, "wall_restraints"), [])


if __name__ == "__main__":
    unittest.main()
