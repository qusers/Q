"""Read Q force-field library (.lib) and parameter (.prm) files into plain lookups.

Deliberately independent of QresFEP and of any one force field: the topology model
(:mod:`QligFEP.alchemy.state`, :mod:`QligFEP.alchemy.diff`) consumes endpoint states
built from these lookups, from OpenFF-derived residue files, or from anything else that
produces per-atom types/charges and per-term bonded parameters.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

#: Element from atomic mass, for mapping sanity checks.
_ELEMENTS = {1: "H", 12: "C", 14: "N", 16: "O", 19: "F", 31: "P", 32: "S", 35: "Cl", 80: "Br", 127: "I"}

WILDCARD = "?"


@dataclass
class LibResidue:
    """One residue entry of a Q library file."""

    name: str
    atoms: list[tuple[str, str, float]]  # (atom name, atom type, charge), library order
    bonds: list[tuple[str, str]]
    impropers: list[tuple[str, str, str, str]]  # names; -X / +X refer to the neighbours
    head: str | None = None
    tail: str | None = None


@dataclass
class QForceField:
    """Residue library plus bonded/nonbonded parameters of one Q force field."""

    residues: dict[str, LibResidue] = field(default_factory=dict)
    atom_types: dict[str, tuple[float, ...]] = field(default_factory=dict)  # vdW params + mass
    bonds: dict[tuple[str, str], tuple[float, float]] = field(default_factory=dict)
    angles: dict[tuple[str, str, str], tuple[float, float]] = field(default_factory=dict)
    torsions: dict[tuple[str, str, str, str], tuple[tuple[float, float, float, float], ...]] = field(
        default_factory=dict
    )
    impropers: dict[tuple[str, str, str, str], tuple[float, float]] = field(default_factory=dict)
    source: tuple[str, ...] = ()

    # -- construction ---------------------------------------------------------

    @classmethod
    def from_files(cls, lib: str | Path, prm: str | Path) -> "QForceField":
        ff = cls(source=(str(lib), str(prm)))
        ff._read_lib(Path(lib))
        ff._read_prm(Path(prm))
        return ff

    @classmethod
    def named(cls, name: str = "OPLSAAM") -> "QForceField":
        """Load one of the force fields shipped with QligFEP (e.g. ``OPLSAAM``)."""
        ff_dir = Path(__file__).resolve().parent.parent / "FF"
        return cls.from_files(ff_dir / f"{name}.lib", ff_dir / f"{name}.prm")

    def _read_lib(self, path: Path) -> None:
        residue: LibResidue | None = None
        section = None
        for raw in path.read_text().splitlines():
            line = raw.split("!", 1)[0].strip()
            header = re.match(r"^\{([^}]+)\}", line)
            if header:
                residue = LibResidue(header.group(1), [], [], [])
                self.residues[residue.name] = residue
                section = None
                continue
            if residue is None or not line or line.startswith("*"):
                continue
            sec = re.match(r"^\[([^]]+)\]", line)
            if sec:
                section = sec.group(1).lower()
                continue
            parts = line.split()
            if section == "atoms" and len(parts) >= 4:
                residue.atoms.append((parts[1], parts[2], float(parts[3])))
            elif section == "bonds" and len(parts) >= 2:
                residue.bonds.append((parts[0], parts[1]))
            elif section == "impropers" and len(parts) >= 4:
                residue.impropers.append(tuple(parts[:4]))
            elif section == "connections" and len(parts) >= 2:
                if parts[0] == "head":
                    residue.head = parts[1]
                elif parts[0] == "tail":
                    residue.tail = parts[1]

    def _read_prm(self, path: Path) -> None:
        section = None
        torsions: dict[tuple[str, str, str, str], list[tuple[float, float, float, float]]] = {}
        for raw in path.read_text().splitlines():
            line = raw.split("!", 1)[0].strip()
            if not line or line.startswith("*"):
                continue
            sec = re.match(r"^\[([^]]+)\]", line)
            if sec:
                section = sec.group(1).lower()
                continue
            p = line.split()
            try:
                if section == "atom_types" and len(p) >= 7:
                    self.atom_types[p[0]] = tuple(float(x) for x in p[1:7])
                elif section == "bonds" and len(p) >= 4:
                    self.bonds[(p[0], p[1])] = (float(p[2]), float(p[3]))
                elif section == "angles" and len(p) >= 5:
                    self.angles[(p[0], p[1], p[2])] = (float(p[3]), float(p[4]))
                elif section == "torsions" and len(p) >= 7:
                    paths = float(p[7]) if len(p) > 7 else 1.0
                    torsions.setdefault(tuple(p[:4]), []).append(
                        (float(p[4]), float(p[5]), float(p[6]), paths)
                    )
                elif section == "impropers" and len(p) >= 6:
                    self.impropers[tuple(p[:4])] = (float(p[4]), float(p[5]))
            except ValueError:
                continue
        # Q encodes a Fourier series as consecutive lines, all but the last with a
        # negative period; keep the terms in file order, compare them as a tuple.
        self.torsions = {key: tuple(terms) for key, terms in torsions.items()}

    # -- lookups --------------------------------------------------------------

    def element(self, atom_type: str) -> str:
        mass = self.atom_types.get(atom_type, (0,) * 6)[5]
        return _ELEMENTS.get(round(mass), "?")

    def bond(self, t: tuple[str, str]):
        return self.bonds.get(t) or self.bonds.get(t[::-1])

    def angle(self, t: tuple[str, str, str]):
        return self.angles.get(t) or self.angles.get(t[::-1])

    def torsion(self, t: tuple[str, str, str, str]):
        for key in (t, t[::-1]):
            if key in self.torsions:
                return self.torsions[key]
        for key in (t, t[::-1]):  # end wildcards, as qprep falls back to them
            for cand in ((WILDCARD, key[1], key[2], key[3]), (key[0], key[1], key[2], WILDCARD),
                         (WILDCARD, key[1], key[2], WILDCARD)):
                if cand in self.torsions:
                    return self.torsions[cand]
        return None

    def improper(self, t: tuple[str, str, str, str]):
        for key in (t, t[::-1]):
            if key in self.impropers:
                return self.impropers[key]
        for key in (t, t[::-1]):
            for cand in ((WILDCARD, key[1], key[2], key[3]), (key[0], key[1], key[2], WILDCARD),
                         (WILDCARD, key[1], key[2], WILDCARD)):
                if cand in self.impropers:
                    return self.impropers[cand]
        return None
