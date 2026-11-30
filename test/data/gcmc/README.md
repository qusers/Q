# Inputs for the GCMC engine tests

`test/q6/test_gcmc.py` builds its topologies with qprep from these files.

| File | Content |
| --- | --- |
| `tip3p.lib`, `tip3p.prm` | TIP3P water as solvent (`HOH`) and as a solute residue (`CWT`) |
| `cwt.fep` | FEP file that makes the first of the two `CWT` solute molecules a set of Q-atoms (state 2 without charges); their coordinates are written by the test |
| `ideal.lib`, `ideal.prm` | three-site solvent without charges or Lennard-Jones terms: an ideal gas of rigid molecules, for which the grand canonical distribution is known exactly |

The torsion and improper sections of the parameter files hold one unused entry
each, because qprep rejects empty sections.
