# -*- coding: utf-8 -*-
from types import SimpleNamespace

import pytest
from cobra import Metabolite, Model, Reaction

from modelseedpy.core.msgrowthphenotypes import (
    MSGrowthPhenotype,
    MSGrowthPhenotypes,
    determine_phenotype_class,
)
from modelseedpy.core.msmedia import MSMedia


def toy_model():
    """
    Glucose (C6) and acetate (C2) each feed a one-carbon biomass precursor,
    so growth equals the carbon taken up: 6 per glucose, 2 per acetate.
    """
    m = Model("toy")
    glc_e = Metabolite("cpd00027_e0", formula="C6H12O6", compartment="e0")
    ac_e = Metabolite("cpd00029_e0", formula="C2H3O2", compartment="e0")
    glc_c = Metabolite("cpd00027_c0", formula="C6H12O6", compartment="c0")
    ac_c = Metabolite("cpd00029_c0", formula="C2H3O2", compartment="c0")
    x = Metabolite("cpd11416_c0", formula="C", compartment="c0")
    reactions = []
    for ext, cyt in ((glc_e, glc_c), (ac_e, ac_c)):
        ex = Reaction("EX_" + ext.id, lower_bound=-1000, upper_bound=1000)
        ex.add_metabolites({ext: -1})
        tr = Reaction("rxn_tr_" + ext.id[:8] + "_c0", lower_bound=0, upper_bound=1000)
        tr.add_metabolites({ext: -1, cyt: 1})
        reactions += [ex, tr]
    glc_rxn = Reaction("rxn00001_c0", lower_bound=0, upper_bound=1000)
    glc_rxn.add_metabolites({glc_c: -1, x: 6})
    ac_rxn = Reaction("rxn00002_c0", lower_bound=0, upper_bound=1000)
    ac_rxn.add_metabolites({ac_c: -1, x: 2})
    bio = Reaction("bio1", lower_bound=0, upper_bound=1000)
    bio.add_metabolites({x: -1})
    m.add_reactions(reactions + [glc_rxn, ac_rxn, bio])
    m.objective = "bio1"
    return m


@pytest.fixture
def phenoset():
    """Acetate at 5 in the base media; one glucose phenotype at 10."""
    s = MSGrowthPhenotypes(base_media=MSMedia.from_dict({"cpd00029": 5}), id="set")
    s.add_phenotypes(
        [
            MSGrowthPhenotype(
                "glc",
                additional_compounds={"cpd00027": 10},
                primary_compounds=["cpd00027"],
                experimental_value=1,
            )
        ]
    )
    return s


def test_phenotype_set_round_trips_through_a_dict(phenoset):
    pheno = phenoset.phenotypes.get_by_id("glc")
    pheno.knockouts = ["rxn00002_c0"]
    pheno.target_element = "C"
    pheno.target_element_limit = 12
    again = MSGrowthPhenotypes.from_dict(phenoset.to_dict())
    assert again.to_dict() == phenoset.to_dict()
    restored = again.phenotypes.get_by_id("glc")
    assert restored.parent is again
    assert restored.objective.to_string() == pheno.objective.to_string()
    assert again.base_media.to_dict("bounds") == {"cpd00029": (-5, 1000)}


def test_each_phenotype_gets_its_own_default_objective():
    a, b = MSGrowthPhenotype("a"), MSGrowthPhenotype("b")
    assert a.objective is not b.objective
    assert a.objective.to_string() == b.objective.to_string()


def test_build_media_keeps_uptakes_and_merges_the_parent_media(phenoset):
    """The base media round-trips through to_dict/from_dict; uptakes must survive."""
    pheno = phenoset.phenotypes.get_by_id("glc")
    pheno.base_media = MSMedia.from_dict({"cpd00007": 20})
    media = pheno.build_media()
    assert {c.id: c.lower_bound for c in media.mediacompounds} == {
        "cpd00007": -20,
        "cpd00027": -10,
        "cpd00029": -5,
    }


def test_simulate_classifies_growth(phenoset):
    result = phenoset.phenotypes.get_by_id("glc").simulate(toy_model())
    assert result["class"] == "CP"
    assert result["objective_value"] == pytest.approx(70)


def test_simulate_applies_knockouts(phenoset):
    pheno = phenoset.phenotypes.get_by_id("glc")
    pheno.knockouts = ["rxn00001_c0"]
    assert pheno.simulate(toy_model())["objective_value"] == pytest.approx(10)


def test_a_phenotype_outside_a_set_simulates_on_its_own_media():
    pheno = MSGrowthPhenotype(
        "glc_only", additional_compounds={"cpd00027": 10}, experimental_value=0
    )
    result = pheno.simulate(toy_model())
    assert result["objective_value"] == pytest.approx(60)
    assert result["class"] == "FP"


def test_target_element_limit_exempts_the_primary_compounds(phenoset):
    """
    The carbon limit (12) binds every exchange except the primary compound's.
    The limit was never stored on the phenotype, and the exemption looked up
    compound ids in a dict keyed by Metabolite, so it never applied.
    """
    pheno = phenoset.phenotypes.get_by_id("glc")
    pheno.target_element = "C"
    pheno.target_element_limit = 12
    result = pheno.simulate(toy_model())
    # limited baseline: 12 carbon in total
    assert result["baseline_objective"] == pytest.approx(12)
    # glucose exempt (60) plus acetate, 10 carbon, under the limit
    assert result["objective_value"] == pytest.approx(70)


def test_simulate_phenotypes_summarises_the_classes(phenoset):
    phenoset.add_phenotypes(
        [MSGrowthPhenotype("none", experimental_value=0, knockouts=["rxn00002_c0"])]
    )
    out = phenoset.simulate_phenotypes(toy_model())
    assert out["data"]["glc"]["class"] == "CP"
    assert out["data"]["none"]["class"] == "CN"
    assert out["data"]["summary"]["accuracy"] == 1.0
    assert out["details"]["Phenotype"] == ["glc", "none"]


@pytest.mark.parametrize(
    "current, experimental, ignore, expected",
    [
        ("P", None, False, "P"),
        ("P", 1, False, "CP"),
        ("P", 0, False, "FP"),
        ("N", 1, False, "FN"),
        ("N", 0, False, "CN"),
        ("N", 1, True, "N"),
    ],
)
def test_determine_phenotype_class(current, experimental, ignore, expected):
    assert determine_phenotype_class(current, experimental, ignore) == expected


def test_from_kbase_object_reads_knockouts_and_compounds():
    media = SimpleNamespace(
        id="glc_media",
        name="Glucose",
        info=SimpleNamespace(id="Carbon-D-Glucose", reference="1/2/3"),
        mediacompounds=[
            SimpleNamespace(id="cpd00027", maxFlux=10, minFlux=-100, concentration=1)
        ],
    )
    api = SimpleNamespace(get_from_ws=lambda ref, ws: media)
    data = {
        "id": "ps",
        "name": "set",
        "source": "lab",
        "source_id": "x",
        "type": "growth",
        "phenotypes": [
            {
                "media_ref": "1/2/3",
                "geneko_refs": ["9/8/genome/geneA"],
                "additionalcompound_refs": ["9/7/biochem/cpd00029"],
                "normalizedGrowth": 0.5,
            }
        ],
    }
    s = MSGrowthPhenotypes.from_kbase_object(data, api)
    pheno = s.phenotypes.get_by_id("Carbon-D-Glucose")
    assert pheno.knockouts == ["geneA"]
    assert pheno.base_media.media_ref == "1/2/3"
    # KBase lists added compounds without uptakes; they get dev's uptake of 100
    assert pheno.additional_compounds == {"cpd00029": 100}
    media = pheno.build_media()
    assert media.find_mediacpd("cpd00029").lower_bound == -100
    assert media.find_mediacpd("cpd00027").lower_bound == -10
    assert MSGrowthPhenotypes.from_dict(s.to_dict()).to_dict() == s.to_dict()
    exported = s.to_kbase_json("9/8/1")["phenotypes"][0]
    assert exported["geneko_refs"] == ["geneA"]
    assert exported["additionalcompound_refs"] == ["cpd00029"]
