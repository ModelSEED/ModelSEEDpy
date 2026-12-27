# -*- coding: utf-8 -*-
import cobra
import pytest

from modelseedpy.core.fbahelper import FBAHelper
from modelseedpy.core.msmodelutl import MSModelUtil
from modelseedpy.fbapkg.flexiblebiomasspkg import classes
from modelseedpy.fbapkg.mspackagemanager import MSPackageManager

COFACTOR = "FLEX_bio1_cpd00100_c0"  # consumed by the biomass reaction, coefficient -2
LIPID = "FLEX_bio1_cpd00200_c0"  # consumed, coefficient -1
BYPRODUCT = "FLEX_bio1_cpd00300_c0"  # made, coefficient 1


def _gurobi():
    try:
        import gurobipy
        import optlang.gurobi_interface

        gurobipy.Model()
        return True
    except Exception:
        return False


requires_gurobi = pytest.mark.skipif(not _gurobi(), reason="needs gurobi")


def _model(with_classes=False, solver="glpk"):
    """Every compound of the biomass reaction can be taken up or excreted."""
    model = cobra.Model("bio")
    model.solver = solver
    mets = {}

    def met(msid, formula="H2O"):
        if msid not in mets:
            mets[msid] = cobra.Metabolite(
                msid + "_c0", formula=formula, compartment="c0"
            )
        return mets[msid]

    stoichiometry = {
        met("cpd00100", "C10"): -2,
        met("cpd00200", "C5"): -1,
        met("cpd00300", "C5"): 1,
        met("cpd11416", None): 1,
    }
    if with_classes:
        for msid in classes["protein"]:
            stoichiometry[met(msid, "C3H7NO2")] = -0.1
        for msid in classes["dna"]:
            stoichiometry[met(msid, "C10H12N5O12P3")] = -0.01
        for msid, coefficient in (
            ("cpd00001", -3),
            ("cpd00002", -5),
            ("cpd00008", 5),
            ("cpd00009", 5),
            ("cpd00012", 0.04),
            ("cpd00067", 5),
        ):
            stoichiometry[met(msid)] = coefficient
    bio = cobra.Reaction("bio1", lower_bound=0, upper_bound=1000)
    bio.add_metabolites(stoichiometry)
    model.add_reactions([bio])
    for msid, metabolite in mets.items():
        exchange = cobra.Reaction("EX_" + msid, lower_bound=-1000, upper_bound=1000)
        exchange.add_metabolites({metabolite: -1})
        model.add_reactions([exchange])
    model.objective = "bio1"
    return model


def _pkg(model):
    return MSPackageManager.get_pkg_mgr(model).getpkg("FlexibleBiomassPkg")


def _build(model, **params):
    params.setdefault("set_min_flex_biomass_objective", False)
    _pkg(model).build_package({"bio_rxn_id": "bio1", **params})
    return model


def _range(model, rxnid):
    """The fluxes a reaction can have while the biomass flux is 1."""
    limits = []
    with model:
        model.reactions.bio1.bounds = (1, 1)
        model.objective = rxnid
        for direction in ("min", "max"):
            model.objective.direction = direction
            limits.append(model.slim_optimize())
    return pytest.approx(limits)


# A positive fraction leaves some of the compound out: it is supplied if the biomass reaction
# consumes it (negative flux), and drained if the biomass reaction makes it.
RANGES = [
    ([-0.5, 0.5], [-1, 1], [-0.5, 0.5]),
    ([0, 1], [-2, 0], [0, 1]),
    ([0.2, 0.5], [-1, -0.4], [0.2, 0.5]),
    ([-0.5, -0.2], [0.4, 1], [-0.5, -0.2]),
    ([0.3, 0.3], [-0.6, -0.6], [0.3, 0.3]),
    ([-0.3, -0.3], [0.6, 0.6], [-0.3, -0.3]),
    ([-0.5, 0], [0, 1], [-0.5, 0]),
    ([0, 0], [0, 0], [0, 0]),
]


@pytest.mark.parametrize("flex,consumed,made", RANGES)
def test_compounds_move_within_the_range(flex, consumed, made):
    model = _build(_model(), flex_coefficient=flex, add_total_biomass_constraint=False)
    assert _range(model, COFACTOR) == consumed
    assert _range(model, BYPRODUCT) == made


@pytest.mark.parametrize("flex,consumed,made", RANGES)
def test_classes_move_within_the_range(flex, consumed, made):
    model = _build(
        _model(with_classes=True),
        use_protein_class=flex,
        use_dna_class=flex,
        use_energy_class=flex,
        add_total_biomass_constraint=False,
    )
    # A class reaction runs backward to leave some of the class out
    assert _range(model, "protein_flex") == [-flex[1], -flex[0]]
    assert _range(model, "dna_flex") == [-flex[1], -flex[0]]
    assert _range(model, "energy_flex") == [-flex[1], -flex[0]]


@pytest.mark.parametrize("first,consumed,made", RANGES)
def test_a_second_build_replaces_the_range(first, consumed, made):
    model = _model()
    _build(model, flex_coefficient=first, add_total_biomass_constraint=False)
    _build(model, flex_coefficient=[-0.5, 0.5], add_total_biomass_constraint=False)
    assert _range(model, COFACTOR) == [-1, 1]
    assert _range(model, BYPRODUCT) == [-0.5, 0.5]
    _build(model, flex_coefficient=first, add_total_biomass_constraint=False)
    assert _range(model, COFACTOR) == consumed
    assert _range(model, BYPRODUCT) == made


def test_a_second_build_drops_the_minimum_of_the_first():
    model = _model()
    _build(model, flex_coefficient=[0.2, 0.5], add_total_biomass_constraint=False)
    _build(model, flex_coefficient=[0, 1], add_total_biomass_constraint=False)
    assert _range(model, COFACTOR) == [-2, 0]


def test_defaults_let_everything_be_left_out_or_doubled():
    model = _build(_model(with_classes=True), add_total_biomass_constraint=False)
    assert _range(model, COFACTOR) == [-2, 2]
    assert _range(model, "protein_flex") == [-1, 1]
    assert _range(model, "dna_flex") == [-1, 1]
    assert _range(model, "energy_flex") == [-1, 1]


def test_class_compounds_have_no_drain_of_their_own():
    model = _build(_model(with_classes=True))
    drains = [r.id for r in model.reactions if r.id.startswith("FLEX_")]
    assert drains == [COFACTOR, LIPID, BYPRODUCT, "FLEX_bio1_cpd11416_c0"]


def _weight(model):
    """What the biomass reaction and the flex reactions take from the cell, by weight."""
    weight = 0
    for rxn in model.reactions:
        if rxn.id == "bio1" or "flex" in rxn.id.lower():
            for metabolite, coefficient in rxn.metabolites.items():
                if metabolite.id != "cpd11416_c0":
                    mass = FBAHelper.metabolite_mw(metabolite)
                    weight -= rxn.flux * coefficient * mass
    return weight


@pytest.mark.parametrize("moved", [COFACTOR, BYPRODUCT, "protein_flex"])
def test_biomass_weight_stays_constant(moved):
    model = _model(with_classes=True)
    model.reactions.bio1.bounds = (1, 1)
    model.optimize()
    before = _weight(model)
    _build(model)
    model.reactions.get_by_id("FLEX_bio1_cpd11416_c0").bounds = (0, 0)
    model.reactions.get_by_id(moved).bounds = (0.4, 0.4)
    assert model.optimize().status == "optimal"
    assert _weight(model) == pytest.approx(before)


def test_minimum_flex_objective_is_the_default():
    model = _model()
    _pkg(model).build_package({"bio_rxn_id": "bio1"})
    assert model.objective.direction == "min"
    model.reactions.bio1.lower_bound = 1
    assert model.slim_optimize() == pytest.approx(0)


def test_objective_is_left_alone_when_asked():
    model = _build(_model())
    assert model.objective.direction == "max"
    assert model.objective.expression.has(model.reactions.bio1.forward_variable)


@pytest.mark.parametrize(
    "solver", ["glpk", pytest.param("gurobi", marks=requires_gurobi)]
)
def test_minimum_flex_counts_what_has_to_change(solver):
    model = _build(
        _model(solver=solver),
        add_total_biomass_constraint=False,
        set_min_flex_biomass_objective=True,
    )
    model.reactions.bio1.lower_bound = 1
    model.reactions.EX_cpd00100.lower_bound = 0
    solution = model.optimize()
    assert solution.objective_value == pytest.approx(2)
    assert solution.fluxes[COFACTOR] == pytest.approx(-2)
    assert solution.fluxes[LIPID] == pytest.approx(0)


def test_minimum_flex_counts_a_product_that_cannot_leave():
    model = _build(
        _model(),
        add_total_biomass_constraint=False,
        set_min_flex_biomass_objective=True,
    )
    model.reactions.bio1.lower_bound = 1
    model.reactions.EX_cpd00300.upper_bound = 0
    solution = model.optimize()
    assert solution.objective_value == pytest.approx(1)
    assert solution.fluxes[BYPRODUCT] == pytest.approx(1)


def test_minimum_flex_counts_classes():
    model = _build(
        _model(with_classes=True),
        add_total_biomass_constraint=False,
        set_min_flex_biomass_objective=True,
    )
    model.reactions.bio1.lower_bound = 1
    model.reactions.EX_cpd00023.lower_bound = 0
    solution = model.optimize()
    assert solution.objective_value == pytest.approx(1)
    assert solution.fluxes["protein_flex"] == pytest.approx(-1)


@pytest.mark.parametrize("with_classes", [False, True])
def test_builds_again_after_a_model_context(with_classes):
    model = _model(with_classes)
    size = len(model.variables), len(model.constraints), len(model.reactions)
    growth = model.slim_optimize()
    for _ in range(2):
        with model:
            _build(model, flex_coefficient=[-0.5, 0.5])
            assert model.slim_optimize() > growth
        assert size == (
            len(model.variables),
            len(model.constraints),
            len(model.reactions),
        )
        assert model.slim_optimize() == pytest.approx(growth)


def test_a_build_inside_a_context_leaves_the_outer_one_in_place():
    model = _model(with_classes=True)
    params = {"add_total_biomass_constraint": False}
    _build(model, flex_coefficient=[0, 1], use_energy_class=[0, 1], **params)
    with model:
        _build(model, flex_coefficient=[-0.5, -0.2], **params)
        assert _range(model, COFACTOR) == [0.4, 1]
    assert _range(model, COFACTOR) == [-2, 0]
    assert _range(model, "energy_flex") == [-1, 0]
    _build(model, flex_coefficient=[0.3, 0.3], **params)
    assert _range(model, COFACTOR) == [-0.6, -0.6]


def test_builds_on_a_model_that_already_has_the_flex_reactions():
    saved = _build(_model(with_classes=True))
    model = cobra.io.from_json(cobra.io.to_json(saved))
    _build(model, use_protein_class=[-0.2, 0.2], add_total_biomass_constraint=False)
    assert _range(model, "protein_flex") == [-0.2, 0.2]


def test_unproducible_biomass_compounds():
    model = _model()
    model.reactions.EX_cpd00100.bounds = (0, 0)
    mdlutl = MSModelUtil.get(model)
    assert mdlutl.find_unproducible_biomass_compounds() == ["cpd00100_c0"]
    assert not [r for r in model.reactions if r.id.startswith("FLEX_")]


def test_unknown_biomass_reaction():
    with pytest.raises(ValueError, match="bio9 not found"):
        _pkg(_model()).build_package({"bio_rxn_id": "bio9"})
