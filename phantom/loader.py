"""Load phantoms.yaml into dataclasses."""
from __future__ import annotations

import logging
from pathlib import Path

import yaml

import config
from phantom.models import Metabolite, ProtonGroup, Tissue

log = logging.getLogger(__name__)


def load_metabolites(path: Path | str = config.PHANTOM_FILE) -> dict[str, Metabolite]:
    """Parse the ``metabolites`` section of the YAML file."""
    raw = yaml.safe_load(Path(path).read_text())
    out: dict[str, Metabolite] = {}
    for name, m in raw["metabolites"].items():
        groups = tuple(ProtonGroup(g["label"], float(g["shift_ppm"]), g["multiplicity"],
                                   float(g["j_hz"]), int(g["n_protons"])) for g in m["groups"])
        out[name] = Metabolite(name, m["full_name"], float(m["t1_s"]), float(m["t2_s"]), groups)
    return out


def load_phantoms(path: Path | str = config.PHANTOM_FILE) -> dict[str, Tissue]:
    """Return ``{key: Tissue}`` for every tissue in the YAML file."""
    raw = yaml.safe_load(Path(path).read_text())
    mets = load_metabolites(path)
    tissues: dict[str, Tissue] = {}
    for key, t in raw["tissues"].items():
        conc = {k: float(v) for k, v in t["concentrations_mM"].items()}
        unknown = set(conc) - set(mets)
        if unknown:
            raise ValueError(f"tissue {key}: unknown metabolites {unknown}")
        tissues[key] = Tissue(key, t["name"], conc, mets)
    log.debug("Loaded %d tissues", len(tissues))
    return tissues


def load_phantom(key: str, path: Path | str = config.PHANTOM_FILE) -> Tissue:
    """Load a single tissue by key (``healthy``, ``glioma``, ``ischemia``)."""
    return load_phantoms(path)[key]
