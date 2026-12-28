# -*- coding: utf-8 -*-
import pandas as pd
import pytest
from cobra import Metabolite, Model, Reaction

from modelseedpy.core.msmodelutl import MSModelUtil, core_rxns


def add_reaction(model, rxn_id, stoichiometry, bounds=(0, 1000)):
    rxn = Reaction(rxn_id, lower_bound=bounds[0], upper_bound=bounds[1])
    model.add_reactions([rxn])
    rxn.add_metabolites(stoichiometry)
    return rxn


@pytest.fixture
def mdlutl(monkeypatch):
    """
    A is taken up and made into B, which biomass must drain at 1 or more.
    A becomes B directly (rxn00148_c0) or in two steps through C.
    """
    model = Model("toy")
    a, b, c = (Metabolite(i + "_c0", compartment="c0") for i in ("a", "b", "c"))
    add_reaction(model, "EX_a_c0", {a: -1}, (-10, 1000))
    add_reaction(model, "rxn00148_c0", {a: -1, b: 1})
    add_reaction(model, "step1_c0", {a: -1, c: 1})
    add_reaction(model, "step2_c0", {c: -1, b: 1})
    add_reaction(model, "bio1", {b: -1}, (1, 1000))
    model.objective = "bio1"
    util = MSModelUtil(model)
    # The real scores need the ModelSEED biochemistry database
    scores = {r.id: {">": 5, "<": 7} for r in model.reactions}
    monkeypatch.setattr(util, "assign_reliability_scores_to_reactions", lambda: scores)
    return util


def solve_without(model, rxn_id):
    with model:
        model.reactions.get_by_id("bio1").upper_bound = 1
        model.reactions.get_by_id(rxn_id).upper_bound = 0
        return model.optimize()


def pairs(items):
    return sorted((item[0].id, item[1]) for item in items)


def test_core_table_entries_are_well_formed():
    assert len(core_rxns) == 248
    assert set(core_rxns.values()) == {"<", ">", "="}
    assert all(rxn_id.endswith("_c0") for rxn_id in core_rxns)


def test_is_core_uses_the_table_for_ids_and_reactions(mdlutl):
    assert mdlutl.is_core("rxn00148_c0") is True
    assert mdlutl.is_core(mdlutl.model.reactions.rxn00148_c0) is True
    assert mdlutl.is_core("step1_c0") is False
    assert mdlutl.is_core("bio1") is False


def test_is_core_prefers_the_model_attribute(mdlutl):
    mdlutl.save_attributes(["step1_c0"], "core_reactions")
    assert mdlutl.is_core("step1_c0") is True
    assert mdlutl.is_core("rxn00148_c0") is False


def test_analysis_finds_the_alternative_route(mdlutl):
    solution = solve_without(mdlutl.model, "step1_c0")
    output = mdlutl.analyze_minimal_reaction_set(solution, "x", print_output=False)
    # bio1 is forced by its lower bound, so it is not tested
    assert set(output) == {"EX_a_c0", "rxn00148_c0"}
    direction, (result,) = output["rxn00148_c0"]
    assert direction == ">"
    assert pairs(result["alternatives"]) == [("step1_c0", ">"), ("step2_c0", ">")]
    assert result["coupled"] == []
    assert result["failed"] is False
    assert result["core"] is True
    assert result["flux"] == pytest.approx(1)
    assert result["score"] == 5


def test_analysis_reports_coupled_and_essential_reactions(mdlutl):
    solution = solve_without(mdlutl.model, "rxn00148_c0")
    output = mdlutl.analyze_minimal_reaction_set(solution, "x", print_output=False)
    step1 = output["step1_c0"][1][0]
    assert pairs(step1["alternatives"]) == [("rxn00148_c0", ">")]
    assert pairs(step1["coupled"]) == [("step2_c0", ">")]
    assert step1["core"] is False
    direction, (uptake,) = output["EX_a_c0"]
    assert direction == "<"
    assert uptake["failed"] is True
    assert uptake["score"] == 7


def test_analysis_restores_bounds_and_objective(mdlutl):
    model = mdlutl.model
    bounds = {r.id: r.bounds for r in model.reactions}
    solution = solve_without(model, "step1_c0")
    mdlutl.analyze_minimal_reaction_set(solution, "x", print_output=False)
    assert {r.id: r.bounds for r in model.reactions} == bounds
    assert model.objective.direction == "max"
    assert model.slim_optimize() == pytest.approx(10)


def test_analysis_writes_the_csv_into_a_new_directory(mdlutl, tmp_path):
    solution = solve_without(mdlutl.model, "step1_c0")
    out = tmp_path / "new" / "dir"
    mdlutl.analyze_minimal_reaction_set(solution, "toy", output_dir=str(out))
    table = pd.read_csv(out / "toy-min_rxn_set_analysis.csv", index_col="id")
    assert table.loc["rxn00148_c0", "alternatives"].count(";") == 1
    assert bool(table.loc["EX_a_c0", "failed"]) is True


def test_analysis_creates_the_default_directory(mdlutl, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    solution = solve_without(mdlutl.model, "step1_c0")
    mdlutl.analyze_minimal_reaction_set(solution, "toy")
    path = tmp_path / "nboutput" / "rxn_analysis" / "toy-min_rxn_set_analysis.csv"
    assert path.exists()
