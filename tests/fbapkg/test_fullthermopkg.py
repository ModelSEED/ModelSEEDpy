# -*- coding: utf-8 -*-
"""FullThermoPkg: formation energies, errors, membrane potential, media concentrations and the
concentration fit. Toy models with a fake database, so no ModelSEEDDatabase is needed."""
import logging
import math

import cobra
import pytest
from cobra.core.dictlist import DictList

from modelseedpy.biochem.modelseed_biochem import ModelSEEDBiochem
from modelseedpy.biochem.modelseed_compound import ModelSEEDCompound2
from modelseedpy.core.msmedia import MediaCompound, MSMedia
from modelseedpy.fbapkg.mspackagemanager import MSPackageManager

LOGGER = "modelseedpy.fbapkg.fullthermopkg"
DEFAULT_CONC = (math.log(1e-6), math.log(0.02))


class _Database:
    def __init__(self, *compounds):
        self.compounds = DictList(compounds)


def _use_database(monkeypatch, *compounds):
    """Serve these compounds as the database; returns the paths it is asked for."""
    asked = []
    database = _Database(*compounds)

    def get(create_if_missing=True, path=None):
        asked.append(path)
        return database

    monkeypatch.setattr(ModelSEEDBiochem, "get", staticmethod(get))
    return asked


@pytest.fixture(autouse=True)
def empty_database(monkeypatch):
    return _use_database(monkeypatch)


def _model(glc=-100.0, pyr=-110.0):
    """glucose_e -> glucose_c -> 2 pyruvate (charge -1), energies in kcal/mol in the notes."""
    m = cobra.Model("full")

    def met(mid, charge, deltag):
        out = cobra.Metabolite(mid, compartment=mid[-2:], charge=charge)
        if deltag is not None:
            out.notes = {"deltag": deltag}
        return out

    ext = met("cpd99027_e0", 0, glc)
    glucose = met("cpd99027_c0", 0, glc)
    pyruvate = met("cpd99020_c0", -1, pyr)
    for rid, stoich, lb, ub in (
        ("EX_cpd99027_e0", {ext: -1}, -10, 1000),
        ("T1", {ext: -1, glucose: 1}, 0, 1000),
        ("R1", {glucose: -1, pyruvate: 2}, -1000, 1000),
        ("DM_cpd99020_c0", {pyruvate: -1}, 0, 1000),
    ):
        rxn = cobra.Reaction(rid, lower_bound=lb, upper_bound=ub)
        rxn.add_metabolites(stoich)
        m.add_reactions([rxn])
    m.objective = "DM_cpd99020_c0"
    return m


def _pkg(model):
    return MSPackageManager.get_pkg_mgr(model).getpkg("FullThermoPkg")


def _build(model=None, **params):
    pkg = _pkg(model or _model())
    pkg.build_package(params)
    return pkg


def _constant(pkg, met_id):
    row = pkg.constraints["potc"][met_id]
    assert row.lb == row.ub
    return row.lb


def _error(pkg, met_id):
    bounds = {pkg.variables[kind][met_id].ub for kind in ("pdgerr", "ndgerr")}
    assert len(bounds) == 1
    return bounds.pop()


def _conc(pkg, met_id="cpd99027_e0"):
    var = pkg.variables["logconc"][met_id]
    return var.lb, var.ub


# ---------------------------------------------------------------- defaults and options ------


def test_defaults():
    pkg = _pkg(_model())
    pkg.build_package()
    simple = pkg.pkgmgr.getpkg("SimpleThermoPkg")
    assert simple.parameters["coupling"] == "tmfa"
    assert simple.parameters["dg_margin"] == 1.0
    assert simple.parameters["max_potential"] == 10000
    assert sorted(simple.variables["zf"]) == ["R1", "T1"]
    assert sorted(simple.variables["zr"]) == ["R1"]
    assert not simple.constraints["thermo"]
    assert pkg.parameters["compartment_potential"] == {"e0": 0, "c0": -160}
    assert pkg.model.slim_optimize() == pytest.approx(20)


def test_an_uphill_reaction_carries_no_flux():
    # 2 pyruvate at -40 kcal/mol lie 20 kcal/mol = 84 kJ/mol above glucose at -100: more than
    # the concentrations and errors can make up
    assert _build(_model(pyr=-40.0)).model.slim_optimize() == pytest.approx(0, abs=1e-6)


def test_tmfa_needs_a_finite_bound_or_flux_big_m():
    m = _model()
    m.reactions.R1.lower_bound = -float("inf")
    with pytest.raises(ValueError, match="R1"):
        _build(m)
    assert _build(m, flux_big_m=500).model.slim_optimize() == pytest.approx(20)
    assert _build(m, flux_big_m=4).model.slim_optimize() == pytest.approx(8)
    assert _build(m, coupling="revbin").model.slim_optimize() == pytest.approx(20)


@pytest.mark.parametrize("option", ["dgbin", "infeasible_model"])
def test_options_that_never_worked_are_refused(option):
    _build(**{option: False})
    with pytest.raises(ValueError, match=option):
        _build(**{option: True})


def test_both_names_of_the_database_path(monkeypatch):
    asked = _use_database(monkeypatch)
    m = _model()
    _build(m, modelseed_path="old")
    assert set(asked) == {"old"}
    asked.clear()
    _build(m, modelseed_db_path="new")
    assert set(asked) == {"new"}
    asked.clear()
    _build(m)  # a path does not outlast its build
    assert set(asked) == {None}


# ------------------------------------------------------------------ formation energies ------


def test_energy_comes_from_the_database_when_the_model_has_none(monkeypatch):
    _use_database(monkeypatch, ModelSEEDCompound2("cpd99027", delta_g=-90.0))
    pkg = _build(_model(glc=None, pyr=None))
    # kcal/mol -> kJ/mol; uncharged, so there is no membrane term
    assert _constant(pkg, "cpd99027_c0") == pytest.approx(-90.0 * 4.184)
    # cpd99020 is not in the database: its potential is left free
    assert "cpd99020_c0" not in pkg.constraints["potc"]


def test_energy_as_text():
    # notes read from an SBML file are text
    pkg = _build(_model(glc="-100.0"))
    assert _constant(pkg, "cpd99027_c0") == pytest.approx(-418.4)


@pytest.mark.parametrize("deltag", [10000000, "10000000", -3000.0])
def test_unknown_or_out_of_range_energy_leaves_the_potential_free(deltag):
    # 10000000 is ModelSEED's "unknown"; -3000 kcal/mol is beyond max_potential in kJ/mol
    pkg = _build(_model(glc=deltag))
    assert list(pkg.constraints["potc"]) == ["cpd99020_c0"]
    assert pkg.model.slim_optimize() == pytest.approx(20)


def test_protons_are_at_ph_7():
    m = _model()
    proton = cobra.Metabolite("cpd00067_e0", compartment="e0", charge=1)
    proton.notes = {"deltag": 0.0}
    m.add_metabolites([proton])
    # RT ln(1e-7) is added back, so the concentration term cancels it at pH 7
    expected = -0.008314 * 298 * math.log(1e-7)
    assert _constant(_build(m), "cpd00067_e0") == pytest.approx(expected)


# ------------------------------------------------------------------ membrane potential ------


def test_membrane_term_is_in_millivolts():
    pkg = _build()
    # charge -1 at -160 mV: -1 * 96.485 kC/mol * -0.160 V = +15.4 kJ/mol
    assert _constant(pkg, "cpd99020_c0") == pytest.approx(-110 * 4.184 + 15.4376)
    assert _constant(pkg, "cpd99027_c0") == pytest.approx(-418.4)


def test_a_custom_compartment_keeps_the_other_defaults():
    pkg = _build(compartment_potential={"p0": -20})
    assert pkg.parameters["compartment_potential"] == {"e0": 0, "c0": -160, "p0": -20}
    assert _constant(pkg, "cpd99020_c0") == pytest.approx(-110 * 4.184 + 15.4376)


@pytest.mark.parametrize("millivolts, warns", [(-160, 0), (400, 1), (1500, 1)])
def test_implausible_potentials_warn(caplog, millivolts, warns):
    m = _model()
    with caplog.at_level(logging.WARNING, logger=LOGGER):
        _build(m, compartment_potential={"c0": millivolts})
    found = [r for r in caplog.records if "compartment_potential" in r.message]
    assert bool(found) == bool(warns)


def test_a_missing_charge_is_taken_as_zero(caplog):
    m = _model()
    for met in m.metabolites:
        met.charge = None
    with caplog.at_level(logging.WARNING, logger=LOGGER):
        pkg = _build(m)
    assert _constant(pkg, "cpd99020_c0") == pytest.approx(-110 * 4.184)
    # it matters only where there is a potential
    warned = {r.message.split()[1] for r in caplog.records if "no charge" in r.message}
    assert warned == {"cpd99020_c0", "cpd99027_c0"}


# ------------------------------------------------------------------------ error bounds ------


def test_database_error_widens_the_default(monkeypatch):
    _use_database(
        monkeypatch,
        ModelSEEDCompound2("cpd99027", delta_g_error=3.0),  # kcal/mol
        ModelSEEDCompound2("cpd99020", delta_g_error=0.2),
    )
    m = _model()
    pkg = _build(m)
    assert _error(pkg, "cpd99027_c0") == pytest.approx(3.0 * 4.184)
    assert _error(pkg, "cpd99020_c0") == 5  # never tighter than the default
    assert _error(_build(m, use_database_error=False), "cpd99027_c0") == 5
    custom = _build(m, custom_deltaG_error={"cpd99027": 1, "cpd99020_c0": 2})
    assert _error(custom, "cpd99027_c0") == 1
    assert _error(custom, "cpd99020_c0") == 2


@pytest.mark.parametrize("error", [None, 23901.43])
def test_no_estimate_errors_are_ignored(monkeypatch, error):
    _use_database(monkeypatch, ModelSEEDCompound2("cpd99027", delta_g_error=error))
    assert _error(_build(), "cpd99027_c0") == 5


def test_a_custom_error_keeps_protons_exact():
    m = _model()
    m.add_metabolites([cobra.Metabolite("cpd00067_c0", compartment="c0", charge=1)])
    assert _error(_build(m, custom_deltaG_error={"cpd99020": 2}), "cpd00067_c0") == 0
    assert _error(_build(m, custom_deltaG_error={"cpd00067": 3}), "cpd00067_c0") == 3


def test_unreadable_database_keeps_the_default_errors(monkeypatch, caplog):
    def get(create_if_missing=True, path=None):
        raise FileNotFoundError("no database")

    monkeypatch.setattr(ModelSEEDBiochem, "get", staticmethod(get))
    with caplog.at_level(logging.WARNING, logger=LOGGER):
        pkg = _build()
    # one warning per build, not one per compound
    assert len([r for r in caplog.records if "ModelSEED database" in r.message]) == 1
    assert _error(pkg, "cpd99027_c0") == 5
    assert pkg.model.slim_optimize() == pytest.approx(20)


def test_min_error_objective():
    pkg = _build(set_min_error_objective=True)
    errors = [v for k in ("pdgerr", "ndgerr") for v in pkg.variables[k].values()]
    coefs = pkg.model.objective.get_linear_coefficients(errors)
    assert pkg.model.objective.direction == "min"
    assert set(coefs.values()) == {1}
    assert pkg.model.slim_optimize() == pytest.approx(0, abs=1e-9)


# --------------------------------------------------------------------------- rebuilding -----


def test_a_rebuild_applies_its_own_bounds():
    m = _model()
    _build(m)
    pkg = _build(
        m, custom_concentrations={"cpd99027_c0": [0.05, 0.1]}, default_max_error=20
    )
    assert _conc(pkg, "cpd99027_c0") == pytest.approx((math.log(0.05), math.log(0.1)))
    assert _conc(pkg, "cpd99020_c0") == pytest.approx(DEFAULT_CONC)
    assert _error(pkg, "cpd99027_c0") == 20
    _build(m)
    assert _conc(pkg, "cpd99027_c0") == pytest.approx(DEFAULT_CONC)
    assert _error(pkg, "cpd99027_c0") == 5


def test_a_rebuild_with_another_max_potential_matches_a_fresh_build():
    # -3000 kcal/mol = -12552 kJ/mol: free at max_potential 10000, pinned at 100000
    m = _model(glc=-3000.0, pyr=-1501.0)
    simple = MSPackageManager.get_pkg_mgr(m).getpkg("SimpleThermoPkg")
    for max_potential, pinned in (
        (10000, ["cpd99020_c0"]),
        (100000, ["cpd99020_c0", "cpd99027_c0", "cpd99027_e0"]),
        (10000, ["cpd99020_c0"]),
    ):
        pkg = _build(m, max_potential=max_potential)
        assert sorted(pkg.constraints["potc"]) == pinned
        rows = sorted(c.name for c in m.constraints if c.name.endswith("_potc"))
        assert rows == [f"{met_id}_potc" for met_id in pinned]
        for kind in ("potential", "dgp"):
            for var in simple.variables[kind].values():
                assert (var.lb, var.ub) == (-max_potential, max_potential)
        assert m.slim_optimize() == pytest.approx(20)


def test_builds_again_after_a_model_context():
    m = _model(pyr=-40.0)
    params = {
        "set_concfit_objective": True,
        "target_concentrations": {"cpd99020_c0": -5.0},
    }
    with m:
        _build(m, **params)
    assert m.slim_optimize() == pytest.approx(20)
    _build(m, **params)
    m.objective = "DM_cpd99020_c0"
    m.objective.direction = "max"
    assert m.slim_optimize() == pytest.approx(0, abs=1e-6)


# --------------------------------------------------------------- media concentrations -------


def _media(concentration):
    media = MSMedia("media", "media")
    media.mediacompounds.append(MediaCompound("cpd99027", -10, 100, concentration))
    return media


def _apply(model, media):
    MSPackageManager.get_pkg_mgr(model).getpkg("KBaseMediaPkg").build_package(media)


@pytest.mark.parametrize("media_first", [True, False])
def test_media_fixes_the_external_concentration(media_first):
    m = _model()
    if media_first:
        _apply(m, _media(0.01))
    pkg = _build(m)
    if not media_first:
        _apply(m, _media(0.01))
    assert _conc(pkg) == pytest.approx((math.log(0.01),) * 2)
    assert _conc(pkg, "cpd99027_c0") == pytest.approx(DEFAULT_CONC)
    assert m.slim_optimize() == pytest.approx(20)
    _build(m)  # a rebuild keeps it
    assert _conc(pkg) == pytest.approx((math.log(0.01),) * 2)


@pytest.mark.parametrize("concentration", [None, 0.001, 0, -1.0])
def test_a_media_without_a_usable_concentration_releases_the_last_one(
    caplog, concentration
):
    m = _model()
    pkg = _build(m, custom_concentrations={"cpd99027_e0": [1e-5, 1e-2]})
    own = _conc(pkg)
    _apply(m, _media(0.01))
    assert _conc(pkg) != pytest.approx(own)
    with caplog.at_level(logging.WARNING, logger=LOGGER):
        _apply(m, _media(concentration))
    assert _conc(pkg) == pytest.approx(own)
    warned = any("is not positive" in r.message for r in caplog.records)
    assert warned == (concentration in (0, -1.0))
    assert m.slim_optimize() == pytest.approx(20)


def test_no_media_releases_the_concentration():
    m = _model()
    pkg = _build(m)
    _apply(m, _media(0.01))
    _apply(m, None)
    assert _conc(pkg) == pytest.approx(DEFAULT_CONC)


def test_media_on_a_model_where_the_package_is_not_built():
    m = _model()
    pkg = _pkg(m)
    _apply(m, _media(0.01))
    assert pkg.variables["logconc"] == {}


# ------------------------------------------------------------------ concentration fit -------

A, B = "cpd99027_c0", "cpd99020_c0"


def _gurobi():
    try:
        cobra.Model("probe").solver = "gurobi"
        return True
    except Exception:
        return False


requires_gurobi = pytest.mark.skipif(not _gurobi(), reason="needs gurobi")


def _fit(solver="glpk", **params):
    """Two metabolites whose log-concentrations must add up to -6.5, so that the targets -2
    and -3 cannot both be met."""
    m = cobra.Model("fit")
    m.add_metabolites([cobra.Metabolite(i, compartment="c0", charge=0) for i in (A, B)])
    m.solver = solver
    pkg = _build(m, custom_concentrations={A: [1e-10, 10], B: [1e-10, 10]}, **params)
    logconc = pkg.variables["logconc"]
    m.add_cons_vars(
        m.problem.Constraint(logconc[A] + logconc[B], lb=-6.5, ub=-6.5, name="total")
    )
    return pkg


def _solution(pkg):
    assert pkg.model.solver.optimize() == "optimal"
    return [pkg.variables["logconc"][i].primal for i in (A, B)]


TARGETS = {A: -2.0, B: -3.0}


@pytest.mark.parametrize(
    "weights, expected",
    [({A: 10.0, B: 1.0}, [-2.0, -4.5]), ({A: 1.0, B: 10.0}, [-3.5, -3.0])],
)
def test_l1_fit_meets_the_heavier_target(weights, expected):
    pkg = _fit()
    pkg.build_concfit_objective(TARGETS, weights)
    assert _solution(pkg) == pytest.approx(expected)


def test_l1_fit_weights():
    pkg = _fit()

    def coefficients(weights):
        pkg.build_concfit_objective(TARGETS, weights)
        slacks = [pkg.variables[k][i] for i in (A, B) for k in ("pconcfit", "nconcfit")]
        coefs = pkg.model.objective.get_linear_coefficients(slacks)
        return [coefs[s] for s in slacks]

    assert coefficients(None) == [1, 1, 1, 1]
    assert coefficients({A: 0, B: 2.5}) == [0, 0, 2.5, 2.5]
    for bad in (-1.0, float("nan"), float("inf"), None):
        with pytest.raises(ValueError):
            coefficients({A: bad})


def test_l1_fit_can_be_repeated_with_other_targets():
    pkg = _fit()
    pkg.build_concfit_objective({A: -2.0})
    pkg.build_concfit_objective(TARGETS)
    pkg.build_concfit_objective({B: -5.0})
    rows = [c.name for c in pkg.model.constraints if c.name.endswith("_concfit")]
    assert rows == [f"{B}_concfit"]
    assert _solution(pkg) == pytest.approx([-1.5, -5.0])


def test_fit_from_build_package():
    params = {"set_concfit_objective": True, "target_concentrations": TARGETS}
    assert sorted(_fit(**params).constraints["concfit"]) == [B, A]
    with pytest.raises(ValueError, match="target_concentrations"):
        _fit(set_concfit_objective=True)
    with pytest.raises(ValueError, match="bogus"):
        _fit(concfit_objective_type="bogus", **params)
    # GLPK cannot hold a quadratic objective
    with pytest.raises(NotImplementedError, match="QP-capable"):
        _fit(concfit_objective_type="l2", **params)


@requires_gurobi
def test_l2_fit_is_weighted_least_squares():
    pkg = _fit("gurobi")
    pkg.build_concfit_objective(TARGETS)  # its slacks and rows must go
    pkg.build_concfit_objective_l2(TARGETS, {A: 10.0, B: 1.0})
    assert pkg.variables["pconcfit"] == pkg.variables["nconcfit"] == {}
    assert pkg.constraints["concfit"] == {}
    # minimize 10 (a + 2)^2 + (b + 3)^2 with a + b = -6.5
    a = (10.0 * -2.0 + 1.0 * (-6.5 + 3.0)) / 11.0
    assert _solution(pkg) == pytest.approx([a, -6.5 - a], rel=1e-4)
