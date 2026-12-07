# -*- coding: utf-8 -*-
"""
Regression tests for gap-filling on a defined minimal medium.

The gap-fill LP can cycle a new exchange reaction (forward and reverse both
nonzero, net uptake small) because exchanges carry no objective weight. The
solution used to be labelled by whichever direction was tested first, so a
net-uptake exchange came out as ">" (secretion). Integration then closed its
uptake, and test_solution deleted the exchange outright, leaving a model that
cannot grow on the very medium it was gap-filled on.
"""
import pytest
from cobra import Metabolite, Model, Reaction

from modelseedpy import MSGapfill, MSMedia
from modelseedpy.core.msmodelutl import MSModelUtil


def _rxn(rid, stoich, lb, ub):
    r = Reaction(rid)
    r.add_metabolites(stoich)
    r.bounds = (lb, ub)
    return r


@pytest.fixture
def media():
    # Minimal medium: glutamine is the only nutrient.
    return MSMedia.from_dict({"cpd00053": 10})


@pytest.fixture
def gapfiller():
    """
    Draft model that can turn cytosolic glutamine into biomass but has no
    transporter and no exchange for extracellular glutamine. The gap-fill model
    is given those two reactions as candidates, as a template would.
    """
    gln_c = Metabolite("cpd00053_c0", compartment="c0")
    bio_c = Metabolite("cpd11416_c0", compartment="c0")
    model = Model("toy")
    model.add_reactions(
        [
            _rxn("rxn00001_c0", {gln_c: -1, bio_c: 1}, 0, 100),
            _rxn("bio1", {bio_c: -1}, 0, 1000),
        ]
    )
    model.objective = "bio1"

    gf = MSGapfill(model, default_gapfill_templates=[], default_target="bio1")
    gfpkg = gf.gfpkgmgr.getpkg("GapfillingPkg")
    gln_e = Metabolite("cpd00053_e0", compartment="e0")
    gf.gfmodel.add_metabolites([gln_e])
    gf.gfmodel.add_reactions(
        [
            _rxn(
                "rxn05155_c0",
                {gln_e: -1, gf.gfmodel.metabolites.cpd00053_c0: 1},
                0,
                100,
            ),
            _rxn("EX_cpd00053_e0", {gln_e: -1}, -100, 100),
        ]
    )
    gfpkg.gapfilling_penalties["rxn05155_c0"] = {"added": 1, "forward": 1}
    gfpkg.gapfilling_penalties["EX_cpd00053_e0"] = {
        "added": 1,
        "forward": 1,
        "reverse": 1,
    }
    return gf


def _cycling_flux_values(gf):
    # The degenerate LP vertex from the bug report: the exchange runs forward
    # 4.89 and reverse 5.0, a net uptake of 0.11.
    flux_values = {
        "rxn05155_c0": {"forward": 0.11, "reverse": 0.0},
        "EX_cpd00053_e0": {"forward": 4.89, "reverse": 5.0},
    }
    for r in gf.gfmodel.reactions:
        flux_values.setdefault(r.id, {"forward": 0.0, "reverse": 0.0})
    return flux_values


def test_compute_gapfilled_solution_labels_by_net_flux(gapfiller):
    gfpkg = gapfiller.gfpkgmgr.getpkg("GapfillingPkg")
    solution = gfpkg.compute_gapfilled_solution(_cycling_flux_values(gapfiller))
    assert solution["new"] == {"rxn05155_c0": ">", "EX_cpd00053_e0": "<"}
    assert solution["reversed"] == {}


def test_compute_gapfilled_solution_skips_pure_cycle(gapfiller):
    gfpkg = gapfiller.gfpkgmgr.getpkg("GapfillingPkg")
    flux_values = _cycling_flux_values(gapfiller)
    flux_values["EX_cpd00053_e0"] = {"forward": 5.0, "reverse": 5.0}
    solution = gfpkg.compute_gapfilled_solution(flux_values)
    assert "EX_cpd00053_e0" not in solution["new"]


def test_integrated_model_grows_on_minimal_media(gapfiller, media):
    gfpkg = gapfiller.gfpkgmgr.getpkg("GapfillingPkg")
    solution = gfpkg.compute_gapfilled_solution(_cycling_flux_values(gapfiller))
    solution.update(
        {"media": media, "target": "bio1", "minobjective": 0.01, "binary_check": False}
    )
    gapfiller.integrate_gapfill_solution(solution, [], link_gaps_to_objective=False)

    model = gapfiller.model
    assert "EX_cpd00053_e0" in model.reactions
    assert solution["new"] == {"rxn05155_c0": ">", "EX_cpd00053_e0": "<"}
    assert solution["growth"] > 0.01
    MSModelUtil.get(model).pkgmgr.getpkg("KBaseMediaPkg").build_package(media)
    assert model.slim_optimize() > 0.01


def test_solution_keeps_reaction_with_other_direction_open(media):
    """
    Even when a gap-filled direction proves unneeded, test_solution must not
    delete a reaction that still carries a nonzero bound the other way: here an
    exchange mislabelled ">" whose uptake the medium opens.
    """
    gln_e = Metabolite("cpd00053_e0", compartment="e0")
    bio_c = Metabolite("cpd11416_c0", compartment="c0")
    model = Model("toy")
    model.add_reactions(
        [
            _rxn("EX_cpd00053_e0", {gln_e: -1}, 0, 100),
            _rxn("rxn05155_c0", {gln_e: -1, bio_c: 1}, 0, 100),
            _rxn("bio1", {bio_c: -1}, 0, 1000),
        ]
    )
    model.objective = "bio1"
    mdlutl = MSModelUtil.get(model)
    solution = {
        "new": {"EX_cpd00053_e0": ">"},
        "reversed": {},
        "media": media,
        "target": "bio1",
        "minobjective": 0.01,
    }

    unneeded = mdlutl.test_solution(solution, keep_changes=True)

    assert [item[0] for item in unneeded] == ["EX_cpd00053_e0"]
    assert "EX_cpd00053_e0" in model.reactions
    mdlutl.pkgmgr.getpkg("KBaseMediaPkg").build_package(media)
    assert model.slim_optimize() > 0.01


def test_solution_unneeded_reversal_keeps_original_reaction(media):
    """An unneeded reversal must undo the reversal, not delete the reaction."""
    gln_e = Metabolite("cpd00053_e0", compartment="e0")
    bio_c = Metabolite("cpd11416_c0", compartment="c0")
    other_c = Metabolite("cpd00001_c0", compartment="c0")
    model = Model("toy")
    model.add_reactions(
        [
            _rxn("EX_cpd00053_e0", {gln_e: -1}, -10, 100),
            _rxn("rxn05155_c0", {gln_e: -1, bio_c: 1}, 0, 100),
            _rxn("bio1", {bio_c: -1}, 0, 1000),
            # Originally irreversible backwards; gap-filling opened it forwards.
            _rxn("rxn00002_c0", {other_c: -1, bio_c: 1}, -100, 100),
        ]
    )
    model.objective = "bio1"
    mdlutl = MSModelUtil.get(model)
    solution = {
        "new": {},
        "reversed": {"rxn00002_c0": ">"},
        "media": media,
        "target": "bio1",
        "minobjective": 0.01,
    }

    unneeded = mdlutl.test_solution(solution, keep_changes=True)

    assert [item[0] for item in unneeded] == ["rxn00002_c0"]
    assert "rxn00002_c0" in model.reactions
    assert model.reactions.rxn00002_c0.bounds == (-100, 0)
