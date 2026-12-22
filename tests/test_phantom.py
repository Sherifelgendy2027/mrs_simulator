import pytest  # noqa: F401  (pytest provides the runner; tests use plain asserts)

from phantom import load_metabolites, load_phantom, load_phantoms
from phantom.models import ProtonGroup


def test_three_tissues_loaded():
    assert set(load_phantoms()) == {"healthy", "glioma", "ischemia"}


def test_metabolite_patterns():
    m = load_metabolites()
    assert any(abs(g.shift_ppm - 2.01) < 1e-9 and g.multiplicity == "singlet" for g in m["NAA"].groups)
    lac = [g for g in m["Lac"].groups if abs(g.shift_ppm - 1.31) < 1e-9][0]
    assert lac.multiplicity == "doublet" and abs(lac.j_hz - 6.9) < 0.5
    assert {g.shift_ppm for g in m["Cr"].groups} >= {3.03, 3.93}
    assert any(abs(g.shift_ppm - 3.2) < 1e-9 for g in m["Cho"].groups)


def test_tissue_trends():
    h, g, i = (load_phantom(k).concentrations_mM for k in ("healthy", "glioma", "ischemia"))
    assert h["Lac"] == 0 and h["NAA"] > g["NAA"] and h["NAA"] > i["NAA"]
    assert g["Cho"] > h["Cho"] and g["Lac"] > 0 and i["Lac"] > 0 and i["Cho"] <= h["Cho"]


def test_components_skip_zero():
    names = [m.name for m, _ in load_phantom("healthy").components()]
    assert "Lac" not in names


def test_invalid_group_rejected():
    with pytest.raises(ValueError):
        ProtonGroup("x", 1.0, "pentet", 0.0, 1)
