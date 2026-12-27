# -*- coding: utf-8 -*-
"""SimpleThermoPkg: the loop-law margin and its two couplings, on toy models."""
import cobra
import pytest

from modelseedpy.fbapkg.mspackagemanager import MSPackageManager


def _model(with_loop=True, with_pump=False):
    """A -> B -> C plus exchanges; optionally an internal cycle B <-> C <-> D <-> B, or a
    two-reaction 'pump' P + Q -> X + R, R -> P + Q... that nets nothing -> X."""
    m = cobra.Model("toy")
    mets = {k: cobra.Metabolite(f"{k}_c0", compartment="c0") for k in "ABCDXPQR"}
    m.add_metabolites(list(mets.values()))

    def rxn(rid, stoich, lb=-1000, ub=1000):
        r = cobra.Reaction(rid, lower_bound=lb, upper_bound=ub)
        r.add_metabolites({mets[k]: v for k, v in stoich.items()})
        m.add_reactions([r])
        return r

    rxn("EX_A_e0", {"A": -1}, lb=-10, ub=0)  # A in
    rxn("EX_C_e0", {"C": -1}, lb=0, ub=1000)  # C out
    rxn("R1", {"A": -1, "B": 1})
    rxn("R2", {"B": -1, "C": 1})
    if with_loop:  # a cycle with no net conversion
        rxn("L1", {"C": -1, "D": 1})
        rxn("L2", {"D": -1, "B": 1})
    if with_pump:  # nothing -> X, through P/Q/R
        rxn("P1", {"P": -1, "Q": -1, "X": 1, "R": 1})
        rxn("P2", {"R": -1, "P": 1, "Q": 1})
        rxn("EX_X_e0", {"X": -1}, lb=0, ub=1000)
    return m


def _max(m, rid, **params):
    MSPackageManager.get_pkg_mgr(m).getpkg("SimpleThermoPkg").build_package(params)
    m.objective = rid
    return m.slim_optimize()


@pytest.mark.parametrize("coupling", ["revbin", "tmfa"])
def test_margin_blocks_internal_cycle(coupling):
    plain = _model()
    plain.objective = "L1"
    assert plain.slim_optimize() == pytest.approx(1000)  # the cycle runs freely
    # eps = 0 is the old behaviour: all-zero potentials satisfy every row
    assert _max(_model(), "L1", dg_margin=0.0, coupling=coupling) == pytest.approx(1000)
    # any eps > 0 forbids the cycle; L1 may only carry flux the network actually needs (none)
    assert _max(_model(), "L1", dg_margin=1.0, coupling=coupling) == pytest.approx(
        0, abs=1e-6
    )


@pytest.mark.parametrize("coupling", ["revbin", "tmfa"])
def test_margin_blocks_the_cycle_backwards(coupling):
    m = _model()
    m.objective = "L1"
    m.objective.direction = "min"
    assert m.slim_optimize() == pytest.approx(-1000)
    pkg = MSPackageManager.get_pkg_mgr(m).getpkg("SimpleThermoPkg")
    pkg.build_package({"coupling": coupling})
    # backwards, L2 and L1 are also a real route from B to C, for the 10 units taken up
    assert m.slim_optimize() == pytest.approx(-10)


@pytest.mark.parametrize("coupling", ["revbin", "tmfa"])
def test_margin_keeps_real_pathways(coupling):
    # A -> B -> C -> out is downhill all the way; the margin must not cost it any flux
    assert _max(
        _model(with_loop=False), "EX_C_e0", dg_margin=1.0, coupling=coupling
    ) == pytest.approx(10)


@pytest.mark.parametrize("coupling", ["revbin", "tmfa"])
def test_margin_cannot_stop_mass_creation(coupling):
    # P1 + P2 net: nothing -> X. It is not a cycle (X leaves), so no loop law excludes it.
    # Documented limitation: this needs mass balance, not thermodynamics.
    m = _model(with_loop=False, with_pump=True)
    assert _max(m, "EX_X_e0", dg_margin=1.0, coupling=coupling) == pytest.approx(1000)


def test_tmfa_leaves_idle_reactions_unconstrained():
    m = _model()
    pkg = MSPackageManager.get_pkg_mgr(m).getpkg("SimpleThermoPkg")
    pkg.build_package({"dg_margin": 1.0, "coupling": "tmfa"})
    # pin R1's dgp at exactly 0: under tmfa R1 can then carry no flux, but the model stays
    # feasible; under revbin the same pin is infeasible because every reaction needs |dgp|>=eps
    pkg.variables["dgp"]["R1"].lb = pkg.variables["dgp"]["R1"].ub = 0
    m.objective = "EX_C_e0"
    assert m.slim_optimize() == pytest.approx(0, abs=1e-6)
    r = _model()
    rp = MSPackageManager.get_pkg_mgr(r).getpkg("SimpleThermoPkg")
    rp.build_package({"dg_margin": 1.0, "coupling": "revbin"})
    rp.variables["dgp"]["R1"].lb = rp.variables["dgp"]["R1"].ub = 0
    r.objective = "EX_C_e0"
    r.slim_optimize()  # nan, not an exception
    assert r.solver.status == "infeasible"


def test_build_package_without_arguments():
    # as MetaboFBAPkg calls it
    m = _model()
    MSPackageManager.get_pkg_mgr(m).getpkg("SimpleThermoPkg").build_package()
    m.objective = "L1"
    assert m.slim_optimize() == pytest.approx(0, abs=1e-6)


def test_thermo_row_bounds():
    # revbin: eps <= dgp + (M + eps) revbin <= M, as two rows. GLPK accepted a solution that
    # broke the single row (test_tmfa_leaves_idle_reactions_unconstrained)
    m = _model(with_loop=False)
    pkg = MSPackageManager.get_pkg_mgr(m).getpkg("SimpleThermoPkg")
    pkg.build_package({"dg_margin": 2.0, "max_potential": 500})
    revbin = pkg.pkgmgr.getpkg("RevBinPkg").variables["revbin"]["R1"]
    dgp = pkg.variables["dgp"]["R1"]
    for kind, bounds in (("thermo", (2.0, None)), ("thermoub", (None, 500))):
        row = pkg.constraints[kind]["R1"]
        assert (row.lb, row.ub) == bounds
        assert row.get_linear_coefficients([dgp, revbin]) == {dgp: 1, revbin: 502}
    assert sorted(pkg.constraints["thermo"]) == ["R1", "R2"]


def test_rebuild_with_another_coupling_replaces_the_rows():
    m = _model()
    pkg = MSPackageManager.get_pkg_mgr(m).getpkg("SimpleThermoPkg")
    pkg.build_package({"dg_margin": 1.0, "coupling": "revbin"})
    m.objective = "L1"
    assert m.slim_optimize() == pytest.approx(0, abs=1e-6)
    # eps = 0 under tmfa must behave as eps = 0, not keep revbin's eps = 1 rows
    pkg.build_package({"dg_margin": 0.0, "coupling": "tmfa"})
    assert not pkg.constraints["thermo"]
    assert m.slim_optimize() == pytest.approx(1000)
    pkg.build_package({"dg_margin": 1.0, "coupling": "tmfa"})
    assert m.slim_optimize() == pytest.approx(0, abs=1e-6)


@pytest.mark.parametrize(
    "params",
    [
        {"dg_margin": 10000.0},
        {"dg_margin": -1.0},
        {"coupling": "tmfa", "flux_big_m": 0},
        {"coupling": "tmfa", "flux_big_m": float("inf")},
        {"coupling": "neither"},
        {"dgbin": True},
    ],
)
def test_bad_parameters_are_rejected(params):
    pkg = MSPackageManager.get_pkg_mgr(_model()).getpkg("SimpleThermoPkg")
    with pytest.raises(ValueError):
        pkg.build_package(params)


def test_tmfa_rejects_an_infinite_bound():
    m = _model()
    m.reactions.R1.upper_bound = float("inf")
    with pytest.raises(ValueError, match="R1"):
        MSPackageManager.get_pkg_mgr(m).getpkg("SimpleThermoPkg").build_package(
            {"coupling": "tmfa"}
        )


@pytest.mark.parametrize("coupling", ["revbin", "tmfa"])
def test_empty_reaction_is_skipped(coupling):
    # a reaction with no metabolites has dgp = 0; under revbin it made the model infeasible
    m = _model(with_loop=False)
    m.add_reactions([cobra.Reaction("EMPTY", lower_bound=-1000, upper_bound=1000)])
    assert _max(m, "EX_C_e0", dg_margin=1.0, coupling=coupling) == pytest.approx(10)


def test_filter_limits_the_rows_to_the_filtered_reactions():
    # the revbin rows index RevBinPkg's binaries, which exist only for the filtered
    # reactions: building every reaction's row raised KeyError
    for coupling in ("revbin", "tmfa"):
        # the whole cycle B -> C -> D -> B is constrained: it cannot run
        m = _model()
        pkg = MSPackageManager.get_pkg_mgr(m).getpkg("SimpleThermoPkg")
        pkg.build_package({"filter": {"R2", "L1", "L2"}, "coupling": coupling})
        assert sorted(pkg.variables["dgp"]) == ["L1", "L2", "R2"]
        m.objective = "L1"
        assert m.slim_optimize() == pytest.approx(0, abs=1e-6)
        # R2 left out: nothing ties the cycle's dgp together, so it runs
        m = _model()
        pkg = MSPackageManager.get_pkg_mgr(m).getpkg("SimpleThermoPkg")
        pkg.build_package({"filter": {"L1", "L2"}, "coupling": coupling})
        assert sorted(pkg.variables["dgp"]) == ["L1", "L2"]
        m.objective = "L1"
        assert m.slim_optimize() == pytest.approx(1000)


def test_flux_big_m_caps_tmfa_flux():
    m = _model(with_loop=False)
    assert _max(m, "EX_C_e0", coupling="tmfa", flux_big_m=4) == pytest.approx(4)


def test_tolerance_warnings(caplog):
    m = _model()
    pkg = MSPackageManager.get_pkg_mgr(m).getpkg("SimpleThermoPkg")
    with caplog.at_level("WARNING", logger="modelseedpy.fbapkg.simplethermopkg"):
        pkg.build_package({"dg_margin": 0.0})
    assert any("exclude nothing" in r.message for r in caplog.records)
    caplog.clear()
    m.solver.configuration.tolerances.integrality = 1e-4
    with caplog.at_level("WARNING", logger="modelseedpy.fbapkg.simplethermopkg"):
        pkg.build_package({"dg_margin": 1.0})
    messages = [r.message for r in caplog.records]
    assert any("lets dgp slip" in msg for msg in messages)
    assert any("trickle" in msg for msg in messages)


@pytest.mark.parametrize("max_potential, warns", [(10000, False), (100000, True)])
def test_warns_when_glpk_cannot_resolve_the_margin(caplog, max_potential, warns):
    m = _model()
    m.solver = "glpk"
    pkg = MSPackageManager.get_pkg_mgr(m).getpkg("SimpleThermoPkg")
    with caplog.at_level("WARNING", logger="modelseedpy.fbapkg.simplethermopkg"):
        pkg.build_package({"max_potential": max_potential})
    assert any("GLPK cannot resolve" in r.message for r in caplog.records) == warns


def test_the_objective_is_left_alone():
    # the package used to replace the objective and leave its direction at "min"
    m = _model(with_loop=False)
    m.objective = "EX_C_e0"
    MSPackageManager.get_pkg_mgr(m).getpkg("SimpleThermoPkg").build_package({})
    assert m.objective.direction == "max"
    assert m.slim_optimize() == pytest.approx(10)


def test_reduced_constraints_builds_no_coupling():
    m = _model()
    pkg = MSPackageManager.get_pkg_mgr(m).getpkg("SimpleThermoPkg")
    pkg.build_package({"reduced_constraints": True})
    assert sorted(pkg.variables["dgp"]) == ["L1", "L2", "R1", "R2"]
    m.objective = "L1"
    assert m.slim_optimize() == pytest.approx(1000)


def test_exclude_reactions():
    m = _model()
    assert _max(m, "L1", exclude_reactions=["L2"]) == pytest.approx(1000)


@pytest.mark.parametrize("coupling", ["revbin", "tmfa"])
def test_a_rebuild_drops_reactions_no_longer_constrained(coupling):
    m = _model()
    pkg = MSPackageManager.get_pkg_mgr(m).getpkg("SimpleThermoPkg")
    pkg.build_package({"coupling": coupling})
    pkg.build_package({"coupling": coupling, "filter": ["R1"]})
    assert list(pkg.variables["dgp"]) == list(pkg.constraints["dgpc"]) == ["R1"]
    names = {v.name for v in m.variables} | {c.name for c in m.constraints}
    assert "R1_dgp" in names and "L1_dgp" not in names and "L1_dgpc" not in names


@pytest.mark.parametrize("coupling", ["revbin", "tmfa"])
def test_builds_again_after_a_model_context(coupling):
    # leaving the block takes the rows out of the solver but not out of the package
    m = _model()
    with m:
        assert _max(m, "L1", coupling=coupling) == pytest.approx(0, abs=1e-6)
    m.objective = "L1"
    assert m.slim_optimize() == pytest.approx(1000)
    assert _max(m, "L1", coupling=coupling) == pytest.approx(0, abs=1e-6)
