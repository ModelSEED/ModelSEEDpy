# -*- coding: utf-8 -*-
import inspect
from types import SimpleNamespace

import pandas as pd
import pytest
from cobra import Metabolite, Model, Reaction

import modelseedpy.core.msatpcorrection as msatpcorrection
import modelseedpy.core.msmodelutl as msmodelutl
from modelseedpy.core.msmedia import MSMedia
from modelseedpy.core.msmodelutl import MSModelUtil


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
def mdlutl():
    return MSModelUtil(toy_model())


# ----------------------------------------------------------------- I/O


@pytest.mark.parametrize("fmt,ext", [("json", ".json"), ("xml", ".xml")])
def test_save_model_and_from_cobrapy_round_trip(mdlutl, tmp_path, fmt, ext):
    path = str(tmp_path / ("toy" + ext))
    mdlutl.save_model(path, format=fmt)
    again = MSModelUtil.from_cobrapy(path)
    assert isinstance(again, MSModelUtil)
    assert sorted(r.id for r in again.model.reactions) == sorted(
        r.id for r in mdlutl.model.reactions
    )
    assert again.model.slim_optimize() == pytest.approx(mdlutl.model.slim_optimize())


def test_save_model_refuses_an_unknown_format(mdlutl, tmp_path):
    with pytest.raises(ValueError, match="Unknown model format"):
        mdlutl.save_model(str(tmp_path / "toy.mat"), format="mat")


def test_from_cobrapy_refuses_an_unknown_extension(tmp_path):
    path = tmp_path / "toy.txt"
    path.write_text("not a model")
    with pytest.raises(ValueError, match="Cannot tell the format"):
        MSModelUtil.from_cobrapy(str(path))


def test_build_from_kbase_json_file_asks_the_factory_for_an_fbamodel():
    calls = []

    class Factory:
        def build_object_from_file(self, filename, kbtype):
            calls.append((filename, kbtype))
            return toy_model()

    kbaseapi = SimpleNamespace(KBaseObjectFactory=Factory)
    util = MSModelUtil.build_from_kbase_json_file("model.json", kbaseapi)
    assert calls == [("model.json", "KBaseFBA.FBAModel")]
    assert "bio1" in util.model.reactions


def test_print_solutions_writes_one_flux_column_per_solution(mdlutl, tmp_path):
    model = mdlutl.model
    with model:
        model.reactions.EX_cpd00029_e0.lower_bound = 0
        model.reactions.EX_cpd00027_e0.lower_bound = -1
        glc = model.optimize()
    with model:
        model.reactions.EX_cpd00027_e0.lower_bound = 0
        model.reactions.EX_cpd00029_e0.lower_bound = -1
        ac = model.optimize()
    path = tmp_path / "solutions.csv"
    mdlutl.print_solutions({"glc": glc, "ac": ac}, filename=str(path))
    table = pd.read_csv(path, index_col="id")
    assert table.loc["bio1", "glc"] == pytest.approx(6)
    assert table.loc["bio1", "ac"] == pytest.approx(2)
    assert len(table) == len(model.reactions)


# ----------------------------------------------------------------- media and objective


@pytest.mark.parametrize(
    "media", [{"cpd00027": 10}, MSMedia.from_dict({"cpd00027": 10})]
)
def test_set_media_accepts_a_dict_or_an_msmedia(mdlutl, media):
    mdlutl.set_media(media)
    assert mdlutl.model.slim_optimize() == pytest.approx(60)


def test_find_met_returns_an_empty_list_when_no_compartment_matches(mdlutl):
    mdlutl.model.add_metabolites([Metabolite("cpd00100_e0", compartment="e0")])
    assert mdlutl.find_met("cpd00100_e0", "c0") == []
    assert mdlutl.find_met("cpd00100", "c0") == []
    assert [m.id for m in mdlutl.find_met("cpd00100", "e0")] == ["cpd00100_e0"]


def test_metabolite_hash_has_no_duplicates_and_reads_set_annotations(mdlutl):
    met = mdlutl.model.metabolites.cpd00027_c0
    met.name = "cpd00027_c0"
    met.annotation["seed.compound"] = {"cpd00027"}
    mdlutl.build_metabolite_hash()
    assert mdlutl.metabolite_hash["cpd00027_c0"] == [met]
    assert mdlutl.metabolite_hash["cpd00027"] == [met]


def test_set_objective_from_phenotype_growth(mdlutl):
    pheno = SimpleNamespace(id="p", type="growth", additional_compounds={})
    assert "bio1" in mdlutl.set_objective_from_phenotype(pheno)
    assert mdlutl.model.objective.direction == "max"


def test_set_objective_from_phenotype_uptake_and_excretion(mdlutl):
    model = mdlutl.model
    pheno = SimpleNamespace(id="p", type="uptake", additional_compounds={"cpd00027": 1})
    mdlutl.set_objective_from_phenotype(pheno)
    assert model.reactions.EX_cpd00027_e0.objective_coefficient == 1
    pheno.type = "excretion"
    mdlutl.set_objective_from_phenotype(pheno)
    assert model.reactions.EX_cpd00027_e0.objective_coefficient == -1
    assert model.objective.direction == "max"


def test_set_objective_from_phenotype_adds_a_missing_exchange(mdlutl):
    model = mdlutl.model
    model.add_metabolites([Metabolite("cpd00100_c0", compartment="c0")])
    missing = []
    pheno = SimpleNamespace(id="p", type="excretion", additional_compounds=["cpd00100"])
    mdlutl.set_objective_from_phenotype(pheno, missing_transporters=missing)
    assert missing == ["cpd00100"]
    ex = model.reactions.EX_cpd00100_c0
    assert (ex.lower_bound, ex.upper_bound) == (0, 1000)
    assert ex.objective_coefficient == -1


def test_set_objective_from_phenotype_default_list_is_not_shared(mdlutl):
    mdlutl.model.add_metabolites([Metabolite("cpd00100_c0", compartment="c0")])
    pheno = SimpleNamespace(id="p", type="uptake", additional_compounds=["cpd00100"])
    mdlutl.set_objective_from_phenotype(pheno)
    default = (
        inspect.signature(MSModelUtil.set_objective_from_phenotype)
        .parameters["missing_transporters"]
        .default
    )
    assert not default


def test_set_objective_from_phenotype_without_the_metabolite(mdlutl):
    mdlutl.model.add_metabolites([Metabolite("cpd00100_e0", compartment="e0")])
    pheno = SimpleNamespace(id="p", type="uptake", additional_compounds=["cpd00100"])
    assert mdlutl.set_objective_from_phenotype(pheno) is None


# ----------------------------------------------------------------- model editing


def add_protons(model):
    model.add_metabolites(
        [
            Metabolite("cpd00067_c0", charge=1, compartment="c0"),
            Metabolite("cpd00067_e0", charge=1, compartment="e0"),
        ]
    )


def test_add_transport_and_exchange_is_charge_balanced(mdlutl):
    model = mdlutl.model
    add_protons(model)
    model.add_metabolites([Metabolite("cpd00100_c0", charge=-2, compartment="c0")])
    transport = mdlutl.add_transport_and_exchange_for_metabolite("cpd00100_c0")
    assert transport.id == "transcpd00100_c0"
    assert sum(m.charge * c for m, c in transport.metabolites.items()) == 0
    assert (transport.lower_bound, transport.upper_bound) == (-1000, 1000)
    ex = model.reactions.EX_cpd00100_e0
    assert (ex.lower_bound, ex.upper_bound) == (0, 1000)


def test_add_transport_and_exchange_with_an_uncharged_metabolite(mdlutl):
    model = mdlutl.model
    add_protons(model)
    model.add_metabolites([Metabolite("cpd00100_c0", compartment="c0")])
    transport = mdlutl.add_transport_and_exchange_for_metabolite(
        "cpd00100_c0", direction=">"
    )
    assert {m.id for m in transport.metabolites} == {"cpd00100_c0", "cpd00100_e0"}
    assert (transport.lower_bound, transport.upper_bound) == (0, 1000)


def test_add_transport_and_exchange_will_not_duplicate_without_override(mdlutl):
    assert mdlutl.add_transport_and_exchange_for_metabolite("cpd00027_c0") is None


class FakeBiochem:
    def __init__(self, reactions):
        self.reactions = reactions


class FakeCompound:
    def __init__(self, id):
        self.id, self.inchi_key, self.formula, self.delta_g = id, "X", "C", -1


def fake_biochem():
    glc, atp = FakeCompound("cpd00027"), FakeCompound("cpd00002")
    rxn = SimpleNamespace(status="OK", delta_g=-12, metabolites={glc: -1, atp: 1})

    class Reactions(dict):
        def get_by_id(self, key):
            return self[key]

    return FakeBiochem(Reactions(rxn00001=rxn))


@pytest.fixture
def scored(mdlutl, monkeypatch):
    monkeypatch.setattr(
        msmodelutl.ModelSEEDBiochem, "get", staticmethod(lambda *a, **k: fake_biochem())
    )
    return mdlutl


def test_reliability_scores(scored):
    scores = scored.assign_reliability_scores_to_reactions()
    # rxn00001: dG -12 penalises reverse 40; ATP produced penalises forward 100
    assert scores["rxn00001_c0"] == {">": 100, "<": 40}
    assert scores["EX_cpd00027_e0"] == {">": -10, "<": -10}
    assert scores["bio1"] == {">": -10, "<": -10}
    # not in the biochemistry
    assert scores["rxn00002_c0"] == {">": 1000, "<": 1000}


def test_reliability_scores_follow_the_active_sets_of_each_call(scored):
    active = [[["rxn00001_c0", ">"]], [["rxn00001_c0", ">"], ["rxn00002_c0", "<"]]]
    first = scored.assign_reliability_scores_to_reactions(active)
    assert first["rxn00001_c0"][">"] == pytest.approx(100 * 1.2)
    assert first["rxn00002_c0"]["<"] == pytest.approx(1000 * 1.1)
    plain = scored.assign_reliability_scores_to_reactions()
    assert plain["rxn00001_c0"] == {">": 100, "<": 40}
    again = scored.assign_reliability_scores_to_reactions(active[:1])
    assert again["rxn00001_c0"][">"] == pytest.approx(100 * 1.1)
    assert scored.reliability_scores is again


# ----------------------------------------------------------------- ATP


def test_get_atputl_builds_once_and_rebuilds_on_request(mdlutl, monkeypatch):
    built = []

    class FakeATPCorrection:
        def __init__(self, *args, **kwargs):
            built.append((args, kwargs))

    monkeypatch.setattr(msatpcorrection, "MSATPCorrection", FakeATPCorrection)
    first = mdlutl.get_atputl(atp_media_filename="atp.tsv", max_gapfilling=5)
    assert mdlutl.get_atputl() is first
    assert len(built) == 1
    args, kwargs = built[0]
    assert args[0] is mdlutl
    assert kwargs["default_media_path"] == "atp.tsv"
    assert kwargs["max_gapfilling"] == 5
    assert mdlutl.get_atputl(remake_atputil=True) is not first


def test_get_atp_tests_reads_saved_attributes(mdlutl):
    glc = MSMedia.from_dict({"cpd00027": 10})
    glc.id = "Glc"
    mdlutl.atputl = SimpleNamespace(media_hash={"Glc": glc})
    mdlutl.attributes["ATP_analysis"] = {
        "tests": {
            "Glc": {"threshold": 0.5, "objective": "bio1"},
            "Gone": {"threshold": 1, "objective": "bio1"},
        }
    }
    tests = mdlutl.get_atp_tests()
    assert tests == [
        {"media": glc, "is_max_threshold": True, "threshold": 0.5, "objective": "bio1"}
    ]
    assert mdlutl.get_atp_tests() is tests


def test_get_atp_tests_without_attributes_or_template(mdlutl):
    mdlutl.atputl = SimpleNamespace(media_hash={})
    assert mdlutl.get_atp_tests() is None


# ----------------------------------------------------------------- gap-fill solutions


def test_convert_solution_to_list_and_find_item(mdlutl):
    solution = {"new": {"rxn00001_c0": ">"}, "reversed": {"rxn00002_c0": "<"}}
    items = mdlutl.convert_solution_to_list(solution)
    assert items == [["rxn00001_c0", ">", "new"], ["rxn00002_c0", "<", "reversed"]]
    assert mdlutl.find_item_in_solution(items, ["rxn00002_c0", "<"])
    assert not mdlutl.find_item_in_solution(items, ["rxn00002_c0", ">"])
    assert mdlutl.find_item_in_solution(items, ["rxn00002_c0", ">"], ignore_dir=True)


def test_check_if_solution_exists_restores_bounds(mdlutl):
    model = mdlutl.model
    # A max-threshold condition passes while growth stays below 1
    condition = {
        "media": MSMedia.from_dict({"cpd00027": 1}),
        "objective": "bio1",
        "is_max_threshold": True,
        "threshold": 1,
    }
    glc_rxn, ac_rxn = model.reactions.rxn00001_c0, model.reactions.rxn00002_c0
    # Without the glucose branch nothing grows on glucose, so the condition passes
    assert mdlutl.check_if_solution_exists([[glc_rxn, ">"]], condition, model)
    # Without the acetate branch glucose still gives growth 6, so it fails
    assert not mdlutl.check_if_solution_exists([[ac_rxn, ">"]], condition, model)
    assert glc_rxn.upper_bound == 1000 and ac_rxn.upper_bound == 1000
