# -*- coding: utf-8 -*-
"""Gapfilling modes of MSGapfill.run_multi_gapfill, and the condition tests behind them"""
import pytest
from cobra import Metabolite, Model, Reaction

from modelseedpy import MSGapfill, MSMedia
from modelseedpy.core.msmodelutl import MSModelUtil
from tests.core.test_msgapfill import (  # noqa: F401
    get_model,
    media_glucose_aerobic,
    template,
)

BIOMASS = "BIOMASS_Ecoli_core_w_GAM_c0"


def _media(media_id, *cpds):
    media = MSMedia.from_dict({cpd: 10 for cpd in cpds})
    media.id = media_id
    return media


MEDIA_A = _media("A", "cpdA")
MEDIA_B = _media("B", "cpdB")
MEDIA_AB = _media("AB", "cpdA", "cpdB")
EMPTY = _media("empty")


def _model(equations):
    """Model from {reaction ID: (equation, lower bound, upper bound)}"""
    model = Model("toy")
    ids = {
        token
        for equation, _, _ in equations.values()
        for token in equation.split()
        if token.startswith("cpd")
    }
    model.add_metabolites(
        [Metabolite(i, compartment=i.split("_")[1]) for i in sorted(ids)]
    )
    for rxn_id, (equation, lower, upper) in equations.items():
        rxn = Reaction(rxn_id)
        model.add_reactions([rxn])
        rxn.reaction = equation
        rxn.bounds = (lower, upper)
    return model


def _gapfill(native, candidates, target="bio1", **kwargs):
    """MSGapfill whose database is candidates: {reaction ID: (equation, penalty, "<"|">"|"=")}"""
    model = _model(native)
    model.objective = target
    gapfill = MSGapfill(model, default_target=target, **kwargs)
    gfpkg = gapfill.gfpkgmgr.getpkg("GapfillingPkg")
    bounds = {">": (0, 100), "<": (-100, 0), "=": (-100, 100)}
    for rxn_id, (equation, penalty, direction) in candidates.items():
        rxn = Reaction(rxn_id)
        gapfill.gfmodel.add_reactions([rxn])
        rxn.reaction = equation
        rxn.bounds = bounds[direction]
        penalties = {"added": 1}
        if direction != "<":
            penalties["forward"] = penalty
        if direction != ">":
            penalties["reverse"] = penalty
        gfpkg.base_gapfilling_penalties[rxn_id] = penalties
    gfpkg.compute_gapfilling_penalties()
    gfpkg.build_gapfilling_objective_function()
    return gapfill


NATIVE = {
    "EX_cpdA_e0": ("cpdA_e0 <=> ", -100, 100),
    "EX_cpdB_e0": ("cpdB_e0 <=> ", -100, 100),
    "rxn00001_c0": ("cpdA_e0 --> cpdX_c0", 0, 100),
    "rxn00002_c0": ("cpdB_e0 --> cpdX_c0", 0, 100),
    "bio1": ("cpdM_c0 --> ", 0, 1000),
}
# On media A or B alone the specific reaction is cheapest, for both the shared one is
CANDIDATES = {
    "rxn00010_c0": ("cpdA_e0 --> cpdM_c0", 1, ">"),
    "rxn00020_c0": ("cpdB_e0 --> cpdM_c0", 1, ">"),
    "rxn00030_c0": ("cpdX_c0 --> cpdM_c0", 1.5, ">"),
}


def _growth(gapfill, media, target="bio1"):
    gapfill.mdlutl.pkgmgr.getpkg("KBaseMediaPkg").build_package(media)
    gapfill.model.objective = target
    return gapfill.model.slim_optimize()


def _added(gapfill):
    return {rxn.id for rxn in gapfill.model.reactions} - set(NATIVE)


# ------------------------------------------------------------------ run_multi_gapfill


def test_default_mode_returns_solutions_without_integrating():
    gapfill = _gapfill(NATIVE, CANDIDATES)
    solutions = gapfill.run_multi_gapfill([MEDIA_A, MEDIA_B], "bio1")
    assert solutions[MEDIA_A]["new"] == {"rxn00010_c0": ">"}
    assert solutions[MEDIA_B]["new"] == {"rxn00020_c0": ">"}
    assert _added(gapfill) == set()


def test_sequential_mode():
    gapfill = _gapfill(NATIVE, CANDIDATES)
    gfpkg = gapfill.gfpkgmgr.getpkg("GapfillingPkg")
    penalties = {k: dict(v) for k, v in gfpkg.gapfilling_penalties.items()}
    solutions = gapfill.run_multi_gapfill(
        [MEDIA_A, MEDIA_B, MEDIA_AB], "bio1", gapfilling_mode="Sequential"
    )
    assert _added(gapfill) == {"rxn00010_c0", "rxn00020_c0"}
    for media in solutions:
        assert solutions[media]["growth"] > 0.01
        assert _growth(gapfill, media) > 0.01
    assert solutions[MEDIA_B]["new"] == {"rxn00020_c0": ">"}
    # The penalties waived between media are back
    assert gfpkg.gapfilling_penalties == penalties
    # Each reaction is reported with the biomass compounds that depend on it
    sensitivity = gapfill.mdlutl.get_attributes("gf_sensitivity")
    assert set(sensitivity["A"]["bio1"]["success"]) == {"rxn00010_c0"}


def test_independent_mode_keeps_only_the_last_solution_open():
    gapfill = _gapfill(NATIVE, CANDIDATES)
    solutions = gapfill.run_multi_gapfill(
        [MEDIA_A, MEDIA_B], "bio1", gapfilling_mode="Independent"
    )
    assert solutions[MEDIA_A]["new"] == {"rxn00010_c0": ">"}
    assert solutions[MEDIA_B]["new"] == {"rxn00020_c0": ">"}
    assert _growth(gapfill, MEDIA_A) == pytest.approx(0)
    assert _growth(gapfill, MEDIA_B) > 0.01


def test_global_mode_pays_for_a_shared_reaction_once(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    gapfill = _gapfill(NATIVE, CANDIDATES)
    solutions = gapfill.run_multi_gapfill(
        [MEDIA_A, MEDIA_B], "bio1", gapfilling_mode="Global"
    )
    assert _added(gapfill) == {"rxn00030_c0"}
    for media in (MEDIA_A, MEDIA_B):
        assert solutions[media]["new"] == {"rxn00030_c0": ">"}
        assert solutions[media]["growth"] > 0.01
        assert _growth(gapfill, media) > 0.01
    assert list(tmp_path.iterdir()) == []


def test_global_mode_uses_a_reaction_in_both_directions():
    """With a target per media: media A needs P -> Q and media B needs Q -> P"""
    native = {
        "EX_cpdA_e0": ("cpdA_e0 <=> ", -100, 100),
        "EX_cpdB_e0": ("cpdB_e0 <=> ", -100, 100),
        "rxn00001_c0": ("cpdA_e0 --> cpdP_c0", 0, 100),
        "rxn00002_c0": ("cpdB_e0 --> cpdQ_c0", 0, 100),
        "bio1": ("cpdQ_c0 --> ", 0, 1000),
        "bio2": ("cpdP_c0 --> ", 0, 1000),
    }
    gapfill = _gapfill(native, {"rxn00010_c0": ("cpdP_c0 <=> cpdQ_c0", 1, "=")})
    solutions = gapfill.run_multi_gapfill(
        [MEDIA_A, MEDIA_B],
        "bio1",
        target_hash={MEDIA_B: "bio2"},
        gapfilling_mode="Global",
    )
    assert solutions[MEDIA_A]["new"] == {"rxn00010_c0": ">"}
    assert solutions[MEDIA_B]["new"] == {"rxn00010_c0": "<"}
    assert gapfill.model.reactions.rxn00010_c0.bounds == (-100, 100)
    assert _growth(gapfill, MEDIA_A, "bio1") > 0.01
    assert _growth(gapfill, MEDIA_B, "bio2") > 0.01


@pytest.mark.parametrize("mode", ["Sequential", "Independent", "Global"])
def test_media_without_a_solution_are_left_out(mode):
    gapfill = _gapfill(NATIVE, CANDIDATES)
    model, mdlutl = gapfill.model, gapfill.mdlutl
    solutions = gapfill.run_multi_gapfill(
        [EMPTY, MEDIA_A], "bio1", gapfilling_mode=mode, integrate_solutions=False
    )
    assert list(solutions) == [MEDIA_A]
    assert (
        gapfill.run_multi_gapfill(
            [EMPTY], "bio1", gapfilling_mode=mode, integrate_solutions=False
        )
        == {}
    )
    # integrate_solutions=False leaves the model alone
    assert gapfill.model is model and gapfill.mdlutl is mdlutl
    assert _added(gapfill) == set()


def test_unknown_mode_is_an_error():
    gapfill = _gapfill(NATIVE, CANDIDATES)
    with pytest.raises(ValueError, match="Cumulative"):
        gapfill.run_multi_gapfill([MEDIA_A], "bio1", gapfilling_mode="Cumulative")
    with pytest.raises(NotImplementedError):
        gapfill.run_multi_gapfill([MEDIA_A], "bio1", simultaneous_gapfilling=True)


# ------------------------------------------------------- run_comprehensive_gapfilling


def _comprehensive(template, get_model, test_conditions):
    # Malate synthase stays in the model, but is blocked without ICL. CYTBD and NADH16 would
    # increase growth, but neither growth nor malate synthase needs them.
    model = get_model(["GLCpts_c0", "ICL_c0", "CYTBD_c0", "NADH16_c0"])
    model.reactions.ATPM_c0.lower_bound = 0
    return MSGapfill(
        model, [template], default_target=BIOMASS, test_conditions=test_conditions
    )


@pytest.mark.parametrize("with_test", [False, True])
def test_comprehensive_gapfilling_activates_native_reactions(
    template, get_model, media_glucose_aerobic, with_test  # noqa: F811
):
    conditions = [
        {
            "media": EMPTY,
            "is_max_threshold": True,
            "threshold": 0.00001,
            "objective": "ATPM_c0",
        }
    ]
    gapfill = _comprehensive(template, get_model, conditions if with_test else [])
    solution = gapfill.run_comprehensive_gapfilling(
        media_glucose_aerobic, prefilter=False, activation_rxn_filter={"MALS_c0"}
    )
    assert solution["new"] == {"GLCpts_c0": ">", "ICL_c0": ">"}
    # Nothing of the activation problem is left in the gapfilling model
    assert not [v for v in gapfill.gfmodel.variables if v.type != "continuous"]
    standard = gapfill.run_gapfilling(media_glucose_aerobic, prefilter=False)
    assert standard["new"] == {"GLCpts_c0": ">"}


def test_comprehensive_mode_keeps_reactions_growth_does_not_need(
    template, get_model, media_glucose_aerobic, monkeypatch  # noqa: F811
):
    gapfill = _comprehensive(template, get_model, [])
    # Activating every native reaction is a large integer problem for GLPK
    run = gapfill.run_comprehensive_gapfilling
    monkeypatch.setattr(
        gapfill,
        "run_comprehensive_gapfilling",
        lambda *args, **kwargs: run(*args, activation_rxn_filter={"MALS_c0"}, **kwargs),
    )
    solutions = gapfill.run_multi_gapfill(
        [media_glucose_aerobic],
        gapfilling_mode="Comprehensive",
        run_sensitivity_analysis=False,
    )
    solution = solutions[media_glucose_aerobic]
    assert solution["new"] == {"GLCpts_c0": ">", "ICL_c0": ">"}
    assert solution["growth"] > 0.01
    assert "ICL_c0" in gapfill.model.reactions


# --------------------------------------------------------- integrate_gapfill_solution


def test_integration_does_not_share_state_between_calls():
    for _ in range(2):
        gapfill = _gapfill(NATIVE, CANDIDATES)
        solution = gapfill.run_gapfilling(MEDIA_A)
        # The third positional argument is link_gaps_to_objective, as before
        result = gapfill.integrate_gapfill_solution(solution, None, False)
        assert result["new"] == solution["new"] == {"rxn00010_c0": ">"}
        assert result["growth"] == solution["growth"] > 0.01
        assert gapfill.cumulative_gapfilling == [["rxn00010_c0", ">", "new"]]
        assert gapfill.mdlutl.get_attributes("gf_sensitivity", {}) == {}


def test_integration_assigns_the_best_gene():
    gapfill = _gapfill(NATIVE, CANDIDATES)
    gapfill.reaction_scores = {
        "rxn00010": {"g1": {"probability": 0.2}, "g2": {"probability": 0.9}}
    }
    gapfill.integrate_gapfill_solution(gapfill.run_gapfilling(MEDIA_A))
    assert gapfill.model.reactions.rxn00010_c0.gene_reaction_rule == "g2"


# ------------------------------------------------------------- penalties and filtering


def test_penalties_are_computed_from_the_base_penalties():
    gapfill = _gapfill(NATIVE, CANDIDATES)
    gfpkg = gapfill.gfpkgmgr.getpkg("GapfillingPkg")
    scores = {"rxn00010": {"g1": 0.75}, "rxn00020": {"g1": {"probability": 1}}}
    for _ in range(2):
        gfpkg.compute_gapfilling_penalties([["rxn00030_c0", ">"]], scores)
        penalties = gfpkg.gapfilling_penalties
        assert penalties["rxn00010_c0"]["forward"] == pytest.approx(1.25)
        assert penalties["rxn00020_c0"]["forward"] == pytest.approx(1)
        assert "forward" not in penalties["rxn00030_c0"]
    gfpkg.compute_gapfilling_penalties()
    assert gfpkg.gapfilling_penalties["rxn00030_c0"]["forward"] == pytest.approx(3)
    # Scores above 1 count as 1, so that no penalty reaches zero
    gfpkg.compute_gapfilling_penalties(reaction_scores={"rxn00010": {"g1": 5}})
    assert gfpkg.gapfilling_penalties["rxn00010_c0"]["forward"] == pytest.approx(1)


def test_prefilter_uses_the_conditions_it_is_given():
    # Candidate rxn00040 lets the model make M from nothing
    candidates = {**CANDIDATES, "rxn00040_c0": (" --> cpdM_c0", 0.5, ">")}
    condition = {
        "media": EMPTY,
        "is_max_threshold": True,
        "threshold": 0.00001,
        "objective": "bio1",
    }
    gapfill = _gapfill(NATIVE, candidates)
    assert gapfill.prefilter(MEDIA_A, "bio1", test_conditions=[condition]) is True
    assert gapfill.gfmodel.reactions.rxn00040_c0.bounds == (0, 0)
    assert gapfill.run_gapfilling(MEDIA_A)["new"] == {"rxn00010_c0": ">"}
    # The filter is saved in the model and can be applied without testing again
    saved = gapfill.mdlutl.get_attributes("gf_filter")
    assert saved["empty"]["bio1"][0.00001] == {"rxn00040_c0": {">": 100}}
    again = _gapfill(NATIVE, candidates)
    again.mdlutl.save_attributes(saved, "gf_filter")
    gfpkg = again.gfpkgmgr.getpkg("GapfillingPkg")
    gfpkg.filter_database_based_on_tests(
        [condition], base_filter=saved, base_target="bio1", base_filter_only=True
    )
    assert again.gfmodel.reactions.rxn00040_c0.bounds == (0, 0)
    assert again.gfmodelutl.get_attributes("gf_filter") == saved


@pytest.mark.parametrize("binary_search", [True, False])
def test_expansion_test_keeps_what_growth_depends_on(binary_search):
    """Waste is made from M by either of two reactions. The search first blames the reaction
    that makes M, but growth depends on it, so both waste reactions are filtered instead."""
    model = _model(
        {
            "EX_cpdA_e0": ("cpdA_e0 <=> ", -100, 100),
            "rxn00001_c0": ("cpdA_e0 --> cpdM_c0", 0, 100),
            "rxn00002_c0": ("cpdM_c0 --> cpdW_c0", 0, 100),
            "rxn00003_c0": ("cpdM_c0 --> cpdW_c0", 0, 100),
            "rxn00004_c0": ("cpdM_c0 --> ", 0, 100),
            "waste": ("cpdW_c0 --> ", 0, 100),
            "bio1": ("cpdM_c0 --> ", 0, 100),
        }
    )
    mdlutl = MSModelUtil.get(model)
    rxns = model.reactions
    ids = ["rxn00002_c0", "rxn00001_c0", "rxn00003_c0", "rxn00004_c0"]
    no_waste = {
        "media": MEDIA_A,
        "is_max_threshold": True,
        "threshold": 0.001,
        "objective": "waste",
    }
    growth = {
        "media": MEDIA_A,
        "is_max_threshold": False,
        "threshold": 0.1,
        "objective": "bio1",
    }
    filtered = mdlutl.reaction_expansion_test(
        [[rxns.get_by_id(i), ">"] for i in ids],
        [no_waste],
        binary_search=binary_search,
        positive_growth=[growth],
        resort_by_score=False,
    )
    assert {item[0].id for item in filtered} == {"rxn00002_c0", "rxn00003_c0"}
    assert rxns.rxn00001_c0.upper_bound == rxns.rxn00004_c0.upper_bound == 100
    assert mdlutl.test_condition_list([no_waste, growth])


def test_expansion_test_without_the_modelseed_database(monkeypatch, caplog):
    def missing(*args, **kwargs):
        raise FileNotFoundError("no database")

    model = _model({"EX_cpdA_e0": ("cpdA_e0 <=> ", -100, 100)})
    mdlutl = MSModelUtil.get(model)
    monkeypatch.setattr("modelseedpy.core.msmodelutl.ModelSEEDBiochem.get", missing)
    assert mdlutl.reaction_expansion_test([], []) == []
    assert "ModelSEED database not found" in caplog.text


# ---------------------------------------------------------------------- test_solution


def test_solution_with_several_conditions():
    model = _model(
        {
            **NATIVE,
            "rxn00010_c0": ("cpdA_e0 --> cpdM_c0", 0, 100),
            "rxn00020_c0": ("cpdB_e0 --> cpdM_c0", 0, 100),
            "rxn00030_c0": ("cpdX_c0 --> cpdY_c0", 0, 100),
        }
    )
    model.objective = "rxn00001_c0"
    mdlutl = MSModelUtil.get(model)
    solution = {
        "new": {"rxn00010_c0": ">", "rxn00020_c0": ">", "rxn00030_c0": ">"},
        "reversed": {},
    }
    before = {rxn.id: rxn.bounds for rxn in model.reactions}
    args = (["bio1", "bio1"], [MEDIA_A, MEDIA_B], [0.01, 0.01])
    assert mdlutl.test_solution(solution, *args) == [["rxn00030_c0", ">", "new"]]
    # Testing changes neither the model nor the solution
    assert {rxn.id: rxn.bounds for rxn in model.reactions} == before
    assert "rxn00001_c0" in str(model.objective)
    assert len(solution["new"]) == 3
    kept = [["rxn00030_c0", ">"]]
    mdlutl.test_solution(solution, *args, True, do_not_remove_list=kept)
    assert model.reactions.rxn00030_c0.bounds == (0, 100)
    mdlutl.test_solution(solution, *args, True)
    assert "rxn00030_c0" not in model.reactions
    # Each condition alone needs less
    unneeded = mdlutl.test_solution([["rxn00020_c0", ">"]], ["bio1"], [MEDIA_A])
    assert unneeded == [["rxn00020_c0", ">"]]


def test_solution_keeps_one_of_two_redundant_exchanges():
    """Every media is rebuilt for every reaction tested, which reopens the exchanges: the one
    already found unneeded has to be closed again before the next is tested"""
    model = _model({**NATIVE, "rxn00030_c0": ("cpdX_c0 --> cpdM_c0", 0, 100)})
    mdlutl = MSModelUtil.get(model)
    unneeded = mdlutl.test_solution(
        [["EX_cpdA_e0", "<", "new"], ["EX_cpdB_e0", "<", "new"]],
        ["bio1", "bio1"],
        [MEDIA_AB, _media("AB2", "cpdA", "cpdB")],
    )
    assert unneeded == [["EX_cpdA_e0", "<", "new"]]


def test_solution_keeps_an_exchange_one_media_opens_the_other_way():
    model = _model(
        {**NATIVE, "rxn00030_c0": ("cpdX_c0 --> cpdM_c0", 0, 100)},
    )
    mdlutl = MSModelUtil.get(model)
    mdlutl.pkgmgr.getpkg("KBaseMediaPkg").build_package(MEDIA_B)
    unneeded = mdlutl.test_solution(
        [["EX_cpdA_e0", ">", "new"]],
        ["bio1", "bio1"],
        [MEDIA_A, MEDIA_B],
        remove_unneeded_reactions=True,
    )
    # Secretion of A is unneeded, and media B closes its uptake, but media A needs it
    assert unneeded == [["EX_cpdA_e0", ">", "new"]]
    assert "EX_cpdA_e0" in model.reactions


@pytest.mark.parametrize("keep_changes", [False, True])
def test_solution_accepts_the_earlier_call(keep_changes):
    model = _model(
        {
            **NATIVE,
            "rxn00010_c0": ("cpdA_e0 --> cpdM_c0", 0, 100),
            "rxn00020_c0": ("cpdB_e0 --> cpdM_c0", 0, 100),
        }
    )
    solution = {
        "new": {"rxn00010_c0": ">", "rxn00020_c0": ">"},
        "reversed": {},
        "media": MEDIA_A,
        "target": "bio1",
        "minobjective": 0.01,
    }
    unneeded = MSModelUtil.get(model).test_solution(solution, keep_changes)
    assert unneeded == [["rxn00020_c0", ">", "new"]]
    assert ("rxn00020_c0" in model.reactions) is not keep_changes
    assert ("rxn00020_c0" in solution["new"]) is not keep_changes
