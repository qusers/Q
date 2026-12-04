"""Atom mapping between two endpoint states.

An :class:`AtomMapping` answers one question only: which atom of endpoint A corresponds
to which atom of endpoint B. It says nothing about whether the mapped atoms keep their
parameters or interactions; that is the job of :class:`~QligFEP.alchemy.diff.AlchemicalTopologyDiff`.

Mapping *policies* (which atoms to map) are separate constructors, because the right
policy depends on the transformation, not on graph isomorphism alone.
"""

from __future__ import annotations

from dataclasses import dataclass

from .state import ChemicalState

#: Backbone atoms QresFEP shares between the two topologies of a canonical mutation.
QRESFEP_BACKBONE = ("N", "H", "CA", "HA", "C", "O")


class MappingError(ValueError):
    """Raised for a mapping that is not a valid partial bijection between two states."""


@dataclass(frozen=True)
class AtomMapping:
    a_to_b: dict[str, str]
    policy: str = "explicit"

    @property
    def b_to_a(self) -> dict[str, str]:
        return {b: a for a, b in self.a_to_b.items()}

    def validate(self, state_a: ChemicalState, state_b: ChemicalState, *, allow_element_change=False):
        if len(set(self.a_to_b.values())) != len(self.a_to_b):
            raise MappingError("mapping is not injective")
        for a, b in self.a_to_b.items():
            if a not in state_a.atoms:
                raise MappingError(f"{a} is not an atom of {state_a.name}")
            if b not in state_b.atoms:
                raise MappingError(f"{b} is not an atom of {state_b.name}")
            atom_a, atom_b = state_a.atoms[a], state_b.atoms[b]
            if atom_a.site != atom_b.site:
                raise MappingError(f"{a}->{b} maps a site atom onto a context atom")
            if not allow_element_change and atom_a.element != atom_b.element:
                raise MappingError(f"{a}->{b} changes element {atom_a.element}->{atom_b.element}")
        for name, atom in state_a.atoms.items():
            if not atom.site and name not in self.a_to_b:
                raise MappingError(f"context atom {name} must be mapped")
        return self

    # -- policies ---------------------------------------------------------------

    @classmethod
    def by_names(cls, state_a, state_b, names, policy="by_names") -> "AtomMapping":
        """Map the listed site names that both states carry, plus all context atoms."""
        context = [n for n, a in state_a.atoms.items() if not a.site and n in state_b.atoms]
        site = [n for n in names if n in state_a.atoms and n in state_b.atoms
                and state_a.atoms[n].site and state_b.atoms[n].site]
        return cls({n: n for n in context + site}, policy).validate(state_a, state_b)

    @classmethod
    def qresfep_dual_topology(cls, state_a, state_b) -> "AtomMapping":
        """The QresFEP-2 policy: share the backbone, give each side chain its own branch.

        ``HA`` is shared except when either end is glycine, as in QresFEP.
        """
        gly = "GLY" in (state_a.name.removeprefix("D-"), state_b.name.removeprefix("D-"))
        names = [n for n in QRESFEP_BACKBONE if not (gly and n == "HA")]
        return cls.by_names(state_a, state_b, names, policy="qresfep_dual_topology")

    @classmethod
    def maximal_by_name(cls, state_a, state_b) -> "AtomMapping":
        """Map every same-named, same-element site atom (e.g. L-X -> D-X)."""
        names = [n for n, a in state_a.atoms.items() if a.site and n in state_b.atoms
                 and state_b.atoms[n].element == a.element]
        return cls.by_names(state_a, state_b, names, policy="maximal_by_name")
