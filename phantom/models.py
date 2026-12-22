"""Typed data structures for numerical tissue phantoms."""
from __future__ import annotations

from dataclasses import dataclass, field

MULTIPLETS = {"singlet": 1, "doublet": 2, "triplet": 3, "quartet": 4}


@dataclass(frozen=True)
class ProtonGroup:
    """One magnetically equivalent set of protons in a metabolite."""
    label: str
    shift_ppm: float          # chemical shift delta [ppm]
    multiplicity: str         # singlet | doublet | triplet | quartet
    j_hz: float               # scalar coupling constant J [Hz]
    n_protons: int            # relative number of protons

    def __post_init__(self) -> None:
        if self.multiplicity not in MULTIPLETS:
            raise ValueError(f"unknown multiplicity {self.multiplicity!r}")
        if self.n_protons <= 0:
            raise ValueError("n_protons must be positive")


@dataclass(frozen=True)
class Metabolite:
    """A metabolite with relaxation times and its proton groups."""
    name: str
    full_name: str
    t1_s: float
    t2_s: float
    groups: tuple[ProtonGroup, ...]


@dataclass(frozen=True)
class Tissue:
    """A tissue phantom: concentrations [mM] of each metabolite."""
    key: str
    name: str
    concentrations_mM: dict[str, float]
    metabolites: dict[str, Metabolite] = field(repr=False)

    def components(self) -> list[tuple[Metabolite, float]]:
        """(metabolite, concentration) pairs with concentration > 0."""
        return [(self.metabolites[k], c) for k, c in self.concentrations_mM.items() if c > 0]
