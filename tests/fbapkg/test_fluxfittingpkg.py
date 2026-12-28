# -*- coding: utf-8 -*-
import cobra
import pytest

from modelseedpy.fbapkg.mspackagemanager import MSPackageManager


def _gurobi():
    try:
        import gurobipy
        import optlang.gurobi_interface

        gurobipy.Model()
        return True
    except Exception:
        return False


requires_gurobi = pytest.mark.skipif(not _gurobi(), reason="needs gurobi")


def _model(solver="glpk", bound=1000):
    """A is taken up and either becomes B (R1, reversible) or leaves (EX_C, forward only)."""
    model = cobra.Model("fit")
    model.solver = solver
    a, b = [cobra.Metabolite(i + "_c0", compartment="c0") for i in "AB"]
    for rxnid, mets, lower in (
        ("EX_A", {a: -1}, -bound),
        ("R1", {a: -1, b: 1}, -bound),
        ("EX_B", {b: -1}, -bound),
        ("EX_C", {a: -1}, 0),
    ):
        reaction = cobra.Reaction(rxnid, lower_bound=lower, upper_bound=bound)
        reaction.add_metabolites(mets)
        model.add_reactions([reaction])
    model.objective = "EX_B"
    return model


def _pkg(model):
    return MSPackageManager.get_pkg_mgr(model).getpkg("FluxFittingPkg")


def _fit(model, target, **params):
    params.setdefault("quadratic_formulation", False)
    _pkg(model).build_package({"target_flux": target, **params})
    return model.optimize()


@pytest.mark.parametrize("target", [5, -5, 0, 700])
def test_linear_fit_reaches_the_target_with_its_sign(target):
    solution = _fit(_model(), {"R1": target})
    assert solution.objective_value == pytest.approx(0)
    assert solution.fluxes["R1"] == pytest.approx(target)


def test_unreachable_target_gives_the_nearest_flux():
    solution = _fit(_model(), {"EX_C": -4})
    assert solution.fluxes["EX_C"] == pytest.approx(0)
    assert solution.objective_value == pytest.approx(4)


def test_linear_error_has_both_signs():
    model = _model(bound=10)
    model.reactions.R1.bounds = (3, 3)
    assert _fit(model, {"R1": 5}).objective_value == pytest.approx(2)
    assert _fit(model, {"R1": 1}).objective_value == pytest.approx(2)


def test_error_does_not_limit_the_flux():
    model = _model()
    model.reactions.R1.bounds = (1000, 1000)
    assert _fit(model, {"R1": -1000}).objective_value == pytest.approx(2000)


def test_weighting_favours_the_larger_target():
    # R1 = EX_B at steady state, so only one of these can be met
    weighted = _fit(_model(), {"R1": 2, "EX_B": 10}, multiply_vfit_by_flux=True)
    assert weighted.fluxes["R1"] == pytest.approx(10)
    assert weighted.objective_value == pytest.approx(16)


def test_weighting_a_zero_target_keeps_a_small_weight():
    model = _model()
    model.reactions.R1.bounds = (3, 3)
    solution = _fit(model, {"EX_B": 0}, multiply_vfit_by_flux=True)
    assert solution.objective_value == pytest.approx(0.0003)


@pytest.mark.parametrize("target", [5, -5, 700])
@pytest.mark.parametrize("lower,upper,sign", [(0, 1000, 1), (-1000, 0, -1)])
def test_total_flux_fits_the_size_in_either_direction(target, lower, upper, sign):
    model = _model()
    model.reactions.R1.bounds = (lower, upper)
    solution = _fit(model, {"R1": target}, totalflux=1)
    assert solution.objective_value == pytest.approx(0)
    assert solution.fluxes["R1"] == pytest.approx(sign * abs(target))


def test_total_flux_cannot_be_met_by_running_both_ways_at_once():
    model = _model()
    model.reactions.EX_B.bounds = (0, 0)
    solution = _fit(model, {"R1": 5}, totalflux=1)
    assert solution.objective_value == pytest.approx(5)


def test_net_flux_fit_adds_no_binaries():
    model = _model()
    _fit(model, {"R1": 5})
    assert not model.solver.is_integer


def test_a_second_fit_replaces_the_first():
    model = _model()
    _fit(model, {"R1": 5})
    solution = _fit(model, {"EX_B": 3})
    assert solution.objective_value == pytest.approx(0)
    assert solution.fluxes["EX_B"] == pytest.approx(3)
    assert list(_pkg(model).constraints["vfitc"]) == ["EX_B"]


@pytest.mark.parametrize("totalflux", [0, 1])
def test_fits_again_after_a_model_context(totalflux):
    model = _model()
    size = len(model.variables), len(model.constraints)
    for target in (5, 7):
        with model:
            solution = _fit(model, {"R1": target}, totalflux=totalflux)
            assert abs(solution.fluxes["R1"]) == pytest.approx(target)
        assert (len(model.variables), len(model.constraints)) == size
    assert model.slim_optimize() == pytest.approx(1000)


@pytest.mark.parametrize(
    "solver", ["glpk", pytest.param("gurobi", marks=requires_gurobi)]
)
@pytest.mark.parametrize("totalflux", [0, 1])
def test_a_fit_inside_a_context_leaves_the_outer_fit_in_place(totalflux, solver):
    model = _model(solver)
    _fit(model, {"R1": 5}, totalflux=totalflux)
    with model:
        assert _fit(model, {"EX_B": 3}, totalflux=totalflux).objective_value == 0
    assert abs(model.optimize().fluxes["R1"]) == pytest.approx(5)
    solution = _fit(model, {"R1": 6}, totalflux=totalflux)
    assert abs(solution.fluxes["R1"]) == pytest.approx(6)


def test_clearing_inside_a_context_is_undone():
    model = _model()
    _fit(model, {"EX_C": -4})
    with model:
        _pkg(model).clear()
        assert not [v for v in model.variables if "vfit" in v.name]
    assert model.slim_optimize() == pytest.approx(4)


def test_reactions_missing_from_the_model_are_ignored():
    solution = _fit(_model(), {"R1": 5, "nope": 9})
    assert solution.fluxes["R1"] == pytest.approx(5)


def test_objective_is_left_alone_when_asked():
    model = _model()
    _pkg(model).build_package({"target_flux": {"R1": 5}, "set_objective": 0})
    assert model.slim_optimize() == pytest.approx(1000)


def test_clearing_keeps_an_objective_that_is_not_the_fit():
    model = _model()
    _pkg(model).build_package({"target_flux": {"R1": 5}, "set_objective": 0})
    _pkg(model).clear()
    assert model.slim_optimize() == pytest.approx(1000)
    assert not [v for v in model.variables if "vfit" in v.name]


def test_quadratic_fit_on_glpk_fails_before_changing_the_model():
    model = _model()
    size = len(model.variables)
    with pytest.raises(ValueError, match="quadratic_formulation=False"):
        _pkg(model).build_package({"target_flux": {"R1": 5}})
    assert len(model.variables) == size


def test_quadratic_row_has_one_signed_error():
    model = _model()
    _pkg(model).build_package({"target_flux": {"R1": 5}, "set_objective": 0})
    row = _pkg(model).constraints["vfitc"]["R1"]
    r1 = model.reactions.R1
    error = _pkg(model).variables["vfit"]["R1"]
    assert row.get_linear_coefficients(
        [error, r1.forward_variable, r1.reverse_variable]
    ) == {error: 1, r1.forward_variable: 1, r1.reverse_variable: -1}
    assert (row.lb, row.ub, error.lb) == (5, 5, -100000)
    assert not _pkg(model).variables["vfitr"]


@requires_gurobi
@pytest.mark.parametrize("weighted,flux", [(False, 6), (True, 26 / 3)])
def test_quadratic_fit_shares_the_error(weighted, flux):
    solution = _fit(
        _model("gurobi"),
        {"R1": 2, "EX_B": 10},
        quadratic_formulation=True,
        multiply_vfit_by_flux=weighted,
    )
    assert solution.fluxes["R1"] == pytest.approx(flux, abs=1e-3)


@requires_gurobi
def test_quadratic_total_flux_fit():
    model = _model("gurobi")
    model.reactions.R1.bounds = (-1000, 0)
    solution = _fit(model, {"R1": 5}, quadratic_formulation=True, totalflux=1)
    assert solution.fluxes["R1"] == pytest.approx(-5, abs=1e-3)
