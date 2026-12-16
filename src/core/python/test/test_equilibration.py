"""Unit tests for heating sequence restraints in fep.equilibration."""
import logging
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

from fep.equilibration import equilibrate, heating
from qgpu.restraints import DistRestraint, SeqRestraint


class FakeEngine:
    """Minimal stand-in for qgpu.Engine that records every update_config() call."""

    def __init__(self):
        self.updates = []
        self.stage_updates = []
        self.loaded_restarts = []
        self._final_file = ""

    def update_config(self, **kwargs):
        self.updates.append(dict(kwargs))
        if "final_file" in kwargs:
            self._final_file = kwargs["final_file"]

    def run(self):
        self.stage_updates.append(dict(self.updates[-1]))
        if self._final_file:
            Path(self._final_file).write_text("fake restart\n")
        return SimpleNamespace(final_upot=-1234.5)

    def load_restart(self, path):
        self.loaded_restarts.append(Path(path))

    def get_state(self):
        return {"coords": "state"}


def _write_fep(directory, atom_indices_1based):
    fep_path = Path(directory) / "FEP1.fep"
    lines = ["[FEP]", "states 2", "", "[atoms]"]
    for q_idx, topo_idx in enumerate(atom_indices_1based, 1):
        lines.append(f"{q_idx:<5d}{topo_idx:<5d}")
    lines.append("")
    fep_path.write_text("\n".join(lines))
    return fep_path


def _make_config(seq_restraints=(), dist_restraints=(), temperature=298.0):
    return SimpleNamespace(
        temperature=temperature,
        seq_restraints=tuple(seq_restraints),
        dist_restraints=tuple(dist_restraints),
    )


class TestEquilibrationRestraints(unittest.TestCase):
    def test_protein_leg_synthesizes_ligand_restraints_stages_1_to_4_only(self):
        with tempfile.TemporaryDirectory() as tmp:
            fep_file = _write_fep(tmp, range(3001, 3061))
            config = _make_config(seq_restraints=())
            engine = FakeEngine()
            restart = Path(tmp) / "end0.re"

            with self.assertLogs("fep", level=logging.INFO) as logs:
                state = equilibrate(engine, config, (1.0, 0.0), restart, fep_file=fep_file)

            self.assertEqual(state, {"coords": "state"})
            self.assertTrue(restart.exists())
            self.assertEqual(len(engine.stage_updates), 5)

            expected_ks = [10.0, 10.0, 5.0, 2.5]
            for i, k in enumerate(expected_ks):
                self.assertEqual(
                    engine.stage_updates[i]["seq_restraints"],
                    [SeqRestraint(ai=3001, aj=3060, k=k, ih=False, to_center=0)],
                )
            # Stage 5 releases synthesized protein-leg ligand restraints
            self.assertEqual(engine.stage_updates[4]["seq_restraints"], [])
            # Template config remains completely untouched for production
            self.assertEqual(config.seq_restraints, ())

            joined = "\n".join(logs.output)
            self.assertIn("3001-3060 (k=10, ih=0, to_center=0)", joined)
            self.assertIn("3001-3060 (k=2.5, ih=0, to_center=0)", joined)
            self.assertIn("seq_restraints: none", joined)

    def test_water_leg_preserves_exact_existing_schedule(self):
        with tempfile.TemporaryDirectory() as tmp:
            fep_file = _write_fep(tmp, range(1, 61))
            water_restr = SeqRestraint(ai=1, aj=60, k=1.0, ih=False, to_center=1)
            pair_restr = DistRestraint(ai=1, aj=31, d1=0.0, d2=0.1, k=0.5)
            config = _make_config(seq_restraints=(water_restr,), dist_restraints=(pair_restr,))
            engine = FakeEngine()

            equilibrate(engine, config, (1.0, 0.0), Path(tmp) / "end0.re", fep_file=fep_file)

            stages = heating(298.0)
            for i, stage in enumerate(stages):
                self.assertEqual(
                    engine.stage_updates[i]["seq_restraints"],
                    [SeqRestraint(ai=1, aj=60, k=stage.k_ligand, ih=False, to_center=stage.to_center)],
                )
                self.assertEqual(
                    engine.stage_updates[i]["dist_restraints"],
                    [DistRestraint(ai=1, aj=31, d1=0.0, d2=0.1, k=stage.k_pair)],
                )

    def test_protein_leg_with_non_ligand_cwt_restraint_outside_q_atoms(self):
        with tempfile.TemporaryDirectory() as tmp:
            fep_file = _write_fep(tmp, range(3001, 3061))
            cwt = SeqRestraint(ai=3100, aj=3100, k=1.0, ih=False, to_center=0)
            config = _make_config(seq_restraints=(cwt,))
            engine = FakeEngine()

            equilibrate(engine, config, (1.0, 0.0), Path(tmp) / "end0.re", fep_file=fep_file)

            for i, k in enumerate((10.0, 10.0, 5.0, 2.5)):
                self.assertEqual(
                    engine.stage_updates[i]["seq_restraints"],
                    [cwt, SeqRestraint(ai=3001, aj=3060, k=k, ih=False, to_center=0)],
                )
            # Stage 5 releases ligand restraint while preserving CWT verbatim
            self.assertEqual(engine.stage_updates[4]["seq_restraints"], [cwt])

    def test_protein_leg_with_coalchemical_water_q_atoms_and_cwt_pin(self):
        with tempfile.TemporaryDirectory() as tmp:
            # Ligand atoms 3001..3060 plus CWT (O=3061, H1=3062, H2=3063) in [atoms]
            fep_file = _write_fep(tmp, range(3001, 3064))
            cwt = SeqRestraint(ai=3061, aj=3061, k=1.0, ih=False, to_center=0)
            config = _make_config(seq_restraints=(cwt,))
            engine = FakeEngine()

            equilibrate(engine, config, (0.0, 1.0), Path(tmp) / "end1.re", fep_file=fep_file)

            for i, k in enumerate((10.0, 10.0, 5.0, 2.5)):
                self.assertEqual(
                    engine.stage_updates[i]["seq_restraints"],
                    [
                        cwt,
                        SeqRestraint(ai=3001, aj=3060, k=k, ih=False, to_center=0),
                        SeqRestraint(ai=3062, aj=3063, k=k, ih=False, to_center=0),
                    ],
                )
            self.assertEqual(engine.stage_updates[4]["seq_restraints"], [cwt])

    def test_water_leg_with_cwt_pin_preserves_cwt_and_rescales_ligand(self):
        with tempfile.TemporaryDirectory() as tmp:
            fep_file = _write_fep(tmp, range(1, 64))
            water_restr = SeqRestraint(ai=1, aj=60, k=1.0, ih=False, to_center=1)
            cwt = SeqRestraint(ai=61, aj=61, k=1.0, ih=False, to_center=0)
            config = _make_config(seq_restraints=(water_restr, cwt))
            engine = FakeEngine()

            equilibrate(engine, config, (1.0, 0.0), Path(tmp) / "end0.re", fep_file=fep_file)

            for i, stage in enumerate(heating(298.0)):
                self.assertEqual(
                    engine.stage_updates[i]["seq_restraints"],
                    [
                        SeqRestraint(ai=1, aj=60, k=stage.k_ligand, ih=False, to_center=stage.to_center),
                        cwt,
                    ],
                )

    def test_non_contiguous_q_atoms_create_separate_ranges(self):
        with tempfile.TemporaryDirectory() as tmp:
            fep_file = _write_fep(tmp, list(range(100, 111)) + list(range(120, 126)))
            config = _make_config(seq_restraints=())
            engine = FakeEngine()

            equilibrate(engine, config, (1.0, 0.0), Path(tmp) / "end0.re", fep_file=fep_file)

            for i, k in enumerate((10.0, 10.0, 5.0, 2.5)):
                self.assertEqual(
                    engine.stage_updates[i]["seq_restraints"],
                    [
                        SeqRestraint(ai=100, aj=110, k=k, ih=False, to_center=0),
                        SeqRestraint(ai=120, aj=125, k=k, ih=False, to_center=0),
                    ],
                )
            self.assertEqual(engine.stage_updates[4]["seq_restraints"], [])

    def test_backward_compatibility_without_fep_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            # Empty seq_restraints without fep_file -> legacy empty list
            config_empty = _make_config(seq_restraints=())
            engine_empty = FakeEngine()
            equilibrate(engine_empty, config_empty, (1.0, 0.0), Path(tmp) / "e1.re")
            for u in engine_empty.stage_updates:
                self.assertEqual(u["seq_restraints"], [])

            # Water-leg seq_restraints without fep_file -> legacy rescaling
            water_restr = SeqRestraint(ai=1, aj=40, k=1.0, ih=False, to_center=1)
            config_water = _make_config(seq_restraints=(water_restr,))
            engine_water = FakeEngine()
            equilibrate(engine_water, config_water, (1.0, 0.0), Path(tmp) / "e2.re")
            for i, stage in enumerate(heating(298.0)):
                self.assertEqual(
                    engine_water.stage_updates[i]["seq_restraints"],
                    [SeqRestraint(ai=1, aj=40, k=stage.k_ligand, ih=False, to_center=stage.to_center)],
                )

    def test_existing_restart_skips_heating(self):
        with tempfile.TemporaryDirectory() as tmp:
            fep_file = _write_fep(tmp, range(3001, 3061))
            restart = Path(tmp) / "end0.re"
            restart.write_text("existing\n")
            engine = FakeEngine()

            equilibrate(engine, _make_config(), (1.0, 0.0), restart, fep_file=fep_file)

            self.assertEqual(engine.loaded_restarts, [restart])
            self.assertEqual(engine.stage_updates, [])


if __name__ == "__main__":
    unittest.main()
