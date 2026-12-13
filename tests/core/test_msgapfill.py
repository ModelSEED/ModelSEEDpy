# -*- coding: utf-8 -*-
import os
import pytest
import json
import cobra
from modelseedpy.core.mstemplate import MSTemplateBuilder
from modelseedpy import MSGapfill, MSMedia


@pytest.fixture
def template():
    with open(
        os.path.join(
            os.path.dirname(__file__), "..", "test_data", "template_core_bigg.json"
        ),
        "r",
    ) as fh:
        return MSTemplateBuilder.from_dict(json.load(fh)).build()


@pytest.fixture
def get_model():
    def _method(ko=None):
        if ko is None:
            ko = []
        with open(
            os.path.join(
                os.path.dirname(__file__), "..", "test_data", "e_coli_core.json"
            ),
            "r",
        ) as fh:
            model_json = json.load(fh)
            model_json["compartments"] = {
                k + "0": v for (k, v) in model_json["compartments"].items()
            }
            metabolites = {}
            for m in model_json["metabolites"]:
                m["id"] += "0"
                m["compartment"] += "0"
                metabolites[m["id"]] = m
            for r in model_json["reactions"]:
                r["metabolites"] = {i + "0": v for (i, v) in r["metabolites"].items()}
                compartments = set(
                    [metabolites[k]["compartment"] for k in r["metabolites"].keys()]
                )
                if r["id"].endswith("_e"):
                    r["id"] += "0"
                elif len(compartments) == 1:
                    r["id"] += "_" + list(compartments)[0]
                else:
                    r["id"] += (
                        "_" + "c0"
                    )  # hack cause there is only combo between e0 and c0

            model_json["reactions"] = [
                x for x in model_json["reactions"] if x["id"] not in ko
            ]
            return cobra.io.from_json(json.dumps(model_json))

    return _method


@pytest.fixture
def media_glucose_aerobic():

    return MSMedia.from_dict(
        {
            "glc__D": (-10, 1000),
            "o2": (-1000, 1000),
            "h": (-1000, 1000),
            "h2o": (-1000, 1000),
            "pi": (-1000, 1000),
            "co2": (-1000, 1000),
            "nh4": (-1000, 1000),
        }
    )


def test_model_default(get_model):
    solution = get_model([]).optimize()
    assert solution.status == "optimal"
    assert solution.objective_value > 0.8


def test_model_no_solution(get_model):
    solution = get_model(["GLCpts_c0"]).optimize()
    assert solution.status == "infeasible"


def test_build_applies_gapfill_reversals(
    monkeypatch, template, get_model, media_glucose_aerobic
):
    """
    MSBuilder.build must apply the "reversed" part of the gapfilling solution, not only "new".
    GAPD_c0 is blocked in the direction glycolysis needs, so gapfilling reverses it
    """
    import modelseedpy.core.msatpcorrection
    from modelseedpy.core.msbuilder import MSBuilder
    from modelseedpy.core.msgenome import MSGenome

    model = get_model()
    model.reactions.BIOMASS_Ecoli_core_w_GAM_c0.id = "bio1"
    model.repair()
    model.reactions.ATPM_c0.lower_bound = 0
    model.reactions.GAPD_c0.bounds = (-1000, 0)
    # build_base_model needs an annotated genome and the default ATP media use ModelSEED ids
    monkeypatch.setattr(MSBuilder, "build_base_model", lambda self, *args: model)
    monkeypatch.setattr(
        modelseedpy.core.msatpcorrection, "load_default_medias", lambda: []
    )

    builder = MSBuilder(MSGenome(), template, template_core=template)
    model_gapfilled, _, _, gap_sol = builder.build(
        "test", media_glucose_aerobic, annotate_with_rast=False
    )

    assert gap_sol == {}
    assert model_gapfilled.reactions.GAPD_c0.bounds == (-1000, 1000)
    assert model_gapfilled.slim_optimize() > 0.1


def test_ms_gap_fill1(template, get_model, media_glucose_aerobic):
    """
    Test gap filling with glucose aerobic requesting minimal growth value
    """
    model = get_model(["CYTBD_c0", "NADH16_c0", "GLCpts_c0", "O2t_c0"])
    gap_fill = MSGapfill(model, [template])
    result = gap_fill.run_gapfilling(
        media_glucose_aerobic, "BIOMASS_Ecoli_core_w_GAM_c0", minimum_obj=0.1
    )
    assert result
    assert "new" in result
    assert "GLCpts_c0" in result["new"]
    assert result["new"]["GLCpts_c0"] == ">"


def test_integrate_gapfill_solution_keeps_reaction_with_infeasible_knockout(
    template, get_model, media_glucose_aerobic
):
    """
    Integrating a solution must keep a gapfilled reaction whose knockout makes the model infeasible
    (e_coli_core ATPM has a lower bound, so without GLCpts_c0 the problem is infeasible, not zero)
    """
    model = get_model(["GLCpts_c0"])
    gap_fill = MSGapfill(model, [template])
    result = gap_fill.run_gapfilling(
        media_glucose_aerobic, "BIOMASS_Ecoli_core_w_GAM_c0", minimum_obj=0.1
    )
    assert result["new"] == {"GLCpts_c0": ">"}

    gap_fill.integrate_gapfill_solution(result, [], link_gaps_to_objective=False)

    assert "GLCpts_c0" in model.reactions
    assert result["new"] == {"GLCpts_c0": ">"}
    assert model.slim_optimize() > 0.1


def test_ms_gap_fill2(template, get_model, media_glucose_aerobic):
    """
    Test gap filling with glucose aerobic requesting higher growth value
    """
    model = get_model(["CYTBD_c0", "NADH16_c0", "GLCpts_c0", "O2t_c0"])
    gap_fill = MSGapfill(model, [template])
    result = gap_fill.run_gapfilling(
        media_glucose_aerobic, "BIOMASS_Ecoli_core_w_GAM_c0", minimum_obj=0.8
    )
    assert result
    assert "new" in result
    assert "GLCpts_c0" in result["new"] and result["new"]["GLCpts_c0"] == ">"
    assert "CYTBD_c0" in result["new"] and result["new"]["CYTBD_c0"] == ">"
    assert "NADH16_c0" in result["new"] and result["new"]["NADH16_c0"] == ">"
    assert "O2t_c0" in result["new"] and result["new"]["O2t_c0"] == ">"
