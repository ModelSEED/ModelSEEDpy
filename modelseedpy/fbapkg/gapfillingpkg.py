# -*- coding: utf-8 -*-

from __future__ import absolute_import

import logging
import sys
import re
import json
from optlang.symbolics import Zero, add
from cobra import Model, Reaction, Metabolite
from cobra.flux_analysis import pfba
from cobra.io import (
    load_json_model,
    save_json_model,
    load_matlab_model,
    save_matlab_model,
    read_sbml_model,
    write_sbml_model,
)
from modelseedpy.fbapkg.basefbapkg import BaseFBAPkg
from modelseedpy.core.fbahelper import FBAHelper

logger = logging.getLogger(__name__)
logger.setLevel(
    logging.WARNING
)  # When debugging - set this to INFO then change needed messages below from DEBUG to INFO

base_blacklist = {"rxn04656": "=", "rxn07589": "<", "rxn07588": "<"}
zero_threshold = 1e-8


class GapfillingPkg(BaseFBAPkg):
    """ """

    def __init__(self, model):
        BaseFBAPkg.__init__(
            self,
            model,
            "gapfilling",
            {"rmaxf": "reaction", "fmaxf": "reaction"},
            {"rmaxfc": "reaction", "fmaxfc": "reaction"},
        )
        self.gapfilling_penalties = None
        self.maxflux_variables = {}

    def build(self, template, minimum_objective=0.01):
        parameters = {
            "default_gapfill_templates": [template],
            "gapfill_all_indecies_with_default_templates": 1,
            "minimum_obj": minimum_objective,
            "set_objective": 1,
        }
        self.build_package(parameters)

    def get_model_index_hash(self):
        """
        Determine all indices that should be gap filled
        :return:
        """
        index_hash = {"none": 0}
        for metabolite in self.model.metabolites:
            if re.search("_[a-z]\d+$", metabolite.id) is not None:
                m = re.search("_([a-z])(\d+)$", metabolite.id)
                if m[1] != "e":
                    if m[2] not in index_hash:
                        index_hash[m[2]] = 0
                    index_hash[m[2]] += 1
            else:
                index_hash["none"] += 1
                # Iterating over all indecies with more than 10 intracellular compounds:
        return index_hash

    def build_package(self, parameters):
        self.validate_parameters(
            parameters,
            [],
            {
                "auto_sink": [
                    "cpd01042",
                    "cpd02701",
                    "cpd11416",
                    "cpd15302",
                    "cpd03091",
                ],
                "extend_with_template": 1,
                "model_penalty": 1,
                "default_gapfill_models": [],
                "default_gapfill_templates": [],
                "gapfill_templates_by_index": {},
                "gapfill_models_by_index": {},
                "reaction_scores": {},
                "gapfill_all_indecies_with_default_templates": 1,
                "gapfill_all_indecies_with_default_models": 1,
                "default_excretion": 100,
                "default_uptake": 0,
                "minimum_obj": 0.01,
                "blacklist": [],
                "base_media": None,
                "objective": self.model.objective,
                "base_media_target_element": "C",
                "default_exchange_penalty": 0.1,
            },
        )

        # Adding model reactions to original reaction list
        self.parameters["original_reactions"] = []
        for rxn in self.model.reactions:
            if FBAHelper.is_ex(rxn):
                continue
            if FBAHelper.is_biomass(rxn):
                continue
            if rxn.lower_bound < 0:
                self.parameters["original_reactions"].append([rxn, "<"])
            if rxn.upper_bound > 0:
                self.parameters["original_reactions"].append([rxn, ">"])

        # Adding constraint for target reaction
        self.set_base_objective(
            self.parameters["objective"], self.parameters["minimum_obj"]
        )

        # Extending model
        self.extend_model_for_gapfilling()

        # Computing gapfilling penalties
        self.compute_gapfilling_penalties()

        # Creating the gapfilling objective function and saving it under self.parameters["gfobj"]
        self.build_gapfilling_objective_function()

    def extend_model_for_gapfilling(self):
        """Extends the model for gapfilling
        Parameters
        ----------
        None
        """
        # Determine all indecies that should be gapfilled
        indexhash = self.get_model_index_hash()
        # Iterating over all indecies with more than 10 intracellular compounds:
        self.base_gapfilling_penalties = dict()
        for index in indexhash:
            if indexhash[index] > 10:
                if index == "none":
                    for template in self.parameters["default_gapfill_templates"]:
                        new_penalties = self.extend_model_with_template_for_gapfilling(
                            template, index
                        )
                        self.base_gapfilling_penalties.update(new_penalties)
                    for gfmdl in self.parameters["default_gapfill_models"]:
                        new_penalties = self.extend_model_with_model_for_gapfilling(
                            gfmdl, index
                        )
                        self.base_gapfilling_penalties.update(new_penalties)
                if index in self.parameters["gapfill_templates_by_index"]:
                    for template in self.parameters["gapfill_templates_by_index"][
                        index
                    ]:
                        new_penalties = self.extend_model_with_template_for_gapfilling(
                            template, index
                        )
                        self.base_gapfilling_penalties.update(new_penalties)
                if index in self.parameters["gapfill_models_by_index"]:
                    for gfmdl in self.parameters["gapfill_models_by_index"]:
                        new_penalties = self.extend_model_with_model_for_gapfilling(
                            gfmdl, index
                        )
                        self.base_gapfilling_penalties.update(new_penalties)
                if self.parameters["gapfill_all_indecies_with_default_templates"]:
                    for template in self.parameters["default_gapfill_templates"]:
                        new_penalties = self.extend_model_with_template_for_gapfilling(
                            template, index
                        )
                        self.base_gapfilling_penalties.update(new_penalties)
                if self.parameters["gapfill_all_indecies_with_default_models"]:
                    for gfmdl in self.parameters["default_gapfill_models"]:
                        new_penalties = self.extend_model_with_model_for_gapfilling(
                            gfmdl, index
                        )
                        self.base_gapfilling_penalties.update(new_penalties)

    def compute_gapfilling_penalties(
        self, exclusion_solution=None, reaction_scores=None
    ):
        """Computes the penalty of every gapfilling candidate from its base penalty
        Parameters
        ----------
        exclusion_solution : [string rxn_id,string direction]
            Solution with reaction directions that should be removed from the gapfilling objective function
        reaction_scores : {string base rxn_id : {string gene : float | {"probability" : float}}}
            Scores between 0 and 1, by default the reaction_scores parameter. A penalty is
            multiplied by 2 - the highest score of the reaction.
        """
        # Copying the inner dictionaries too, because both steps below change them
        self.gapfilling_penalties = {
            rxn_id: dict(penalties)
            for rxn_id, penalties in self.base_gapfilling_penalties.items()
        }
        # Removing exclusion solution reactions from penalties dictionary
        if exclusion_solution:
            for item in exclusion_solution:
                if item[0] in self.gapfilling_penalties:
                    if (
                        item[1] == ">"
                        and "forward" in self.gapfilling_penalties[item[0]]
                    ):
                        del self.gapfilling_penalties[item[0]]["forward"]
                    elif (
                        item[1] == "<"
                        and "reverse" in self.gapfilling_penalties[item[0]]
                    ):
                        del self.gapfilling_penalties[item[0]]["reverse"]
        # Rescaling penalties by reaction scores and saving genes
        if not reaction_scores:
            reaction_scores = self.parameters["reaction_scores"]
        for reaction in self.gapfilling_penalties:
            rxnid = reaction.split("_")[0]
            highest_score = 0
            if rxnid in reaction_scores:
                for gene in reaction_scores[rxnid]:
                    score = None
                    if isinstance(reaction_scores[rxnid][gene], dict):
                        score = reaction_scores[rxnid][gene]["probability"]
                    else:
                        score = reaction_scores[rxnid][gene]
                    if highest_score < score:
                        highest_score = score
            factor = 2 - min(highest_score, 1)
            if "reverse" in self.gapfilling_penalties[reaction]:
                self.gapfilling_penalties[reaction]["reverse"] = (
                    factor * self.gapfilling_penalties[reaction]["reverse"]
                )
            if "forward" in self.gapfilling_penalties[reaction]:
                self.gapfilling_penalties[reaction]["forward"] = (
                    factor * self.gapfilling_penalties[reaction]["forward"]
                )

    def build_gapfilling_objective_function(self):
        """Builds gapfilling objective function for model"""
        reaction_objective = self.model.problem.Objective(Zero, direction="min")
        obj_coef = dict()
        for reaction in self.model.reactions:
            if reaction.id in self.gapfilling_penalties:
                # Minimizing gapfilled reactions
                if "reverse" in self.gapfilling_penalties[reaction.id]:
                    obj_coef[reaction.reverse_variable] = abs(
                        self.gapfilling_penalties[reaction.id]["reverse"]
                    )
                if "forward" in self.gapfilling_penalties[reaction.id]:
                    obj_coef[reaction.forward_variable] = abs(
                        self.gapfilling_penalties[reaction.id]["forward"]
                    )
            else:
                obj_coef[reaction.forward_variable] = 0
                obj_coef[reaction.reverse_variable] = 0
        self.model.objective = reaction_objective
        reaction_objective.set_linear_coefficients(obj_coef)
        self.parameters["gfobj"] = self.model.objective

    def create_max_flux_variables(self):
        """Creates max flux variables needed for the global gapfilling formulation
        Parameters
        ----------
        """
        for reaction in self.model.reactions:
            if reaction.id in self.gapfilling_penalties:
                if "reverse" in self.gapfilling_penalties[reaction.id]:
                    if reaction.id not in self.maxflux_variables:
                        self.maxflux_variables[reaction.id] = {}
                    self.maxflux_variables[reaction.id][
                        "reverse"
                    ] = self.build_variable("rmaxf", 0, 1000, "continuous", reaction)
                    self.build_constraint(
                        "rmaxfc",
                        0,
                        None,
                        {
                            reaction.reverse_variable: -1,
                            self.maxflux_variables[reaction.id]["reverse"]: 1,
                        },
                        reaction,
                    )
                if "forward" in self.gapfilling_penalties[reaction.id]:
                    if reaction.id not in self.maxflux_variables:
                        self.maxflux_variables[reaction.id] = {}
                    self.maxflux_variables[reaction.id][
                        "forward"
                    ] = self.build_variable("fmaxf", 0, 1000, "continuous", reaction)
                    self.build_constraint(
                        "fmaxfc",
                        0,
                        None,
                        {
                            reaction.forward_variable: -1,
                            self.maxflux_variables[reaction.id]["forward"]: 1,
                        },
                        reaction,
                    )

    def set_base_objective(self, objective, minobjective):
        """Sets the base objective for the model
        Parameters
        ----------
        objective : string | model.objective
            ID of reaction to be maximized as the objective or model objective object
        minobjective : float
            Minimal objective value to be used
        """
        # Setting the objective based on the objective argument
        if isinstance(objective, str):
            self.model.objective = self.model.reactions.get_by_id(
                objective
            ).flux_expression
            self.model.objective.direction = "max"
        else:
            self.model.objective = objective
        # Setting original objective field
        self.original_objective = self.model.objective
        # Setting minimal objective constraint
        self.pkgmgr.getpkg("ObjConstPkg").clear()
        if minobjective:
            # Keep parameters["minimum_obj"] in sync with the requested minimum so
            # later reset_objective_minimum(self.parameters["minimum_obj"]) calls
            # (e.g. inside test_gapfill_database) restore the correct biomass floor
            # rather than the stale construction-time default. Without this, a
            # run_gapfilling(minimum_obj=X) with X above the default is silently
            # relaxed back to the default before the final optimization.
            self.parameters["minimum_obj"] = minobjective
            if self.model.objective.direction == "max":
                self.pkgmgr.getpkg("ObjConstPkg").build_package(minobjective, None)
            else:
                self.pkgmgr.getpkg("ObjConstPkg").build_package(None, minobjective)

    def extend_model_with_model_for_gapfilling(self, source_model, index):
        new_metabolites = {}
        new_reactions = {}
        new_exchange = []
        new_demand = []
        new_penalties = dict()
        local_remap = {}
        # Adding metabolites from source model to gapfill model
        for cobra_metabolite in source_model.metabolites:
            original_id = cobra_metabolite.id
            if re.search("(.+)_([a-z])\d+$", cobra_metabolite.id) != None:
                m = re.search("(.+)_([a-z])\d+$", cobra_metabolite.id)
                if m[2] == "e":
                    cobra_metabolite.compartment = "e0"
                    cobra_metabolite.id = m[1] + "_e0"
                else:
                    cobra_metabolite.compartment = m[2] + index
                    cobra_metabolite.id = m[1] + "_" + m[2] + index
                if (
                    cobra_metabolite.id not in self.model.metabolites
                    and cobra_metabolite.id not in new_metabolites
                ):
                    new_metabolites[cobra_metabolite.id] = cobra_metabolite
                    local_remap[original_id] = cobra_metabolite
                    if m[1] + "_" + m[2] in self.parameters["auto_sink"]:
                        new_demand.append(cobra_metabolite)
                    if m[2] == "e":
                        new_exchange.append(cobra_metabolite)
        # Adding all metabolites to model prior to adding reactions
        self.model.add_metabolites(new_metabolites.values())
        # Adding reactions from source model to gapfill model
        for modelreaction in source_model.reactions:
            if re.search("(.+)_([a-z])\d+$", modelreaction.id) != None:
                m = re.search("(.+)_([a-z])\d+$", modelreaction.id)
                if m[1] not in self.parameters["blacklist"]:
                    if m[1] in base_blacklist:
                        if base_blacklist[m[1]] == ">" or base_blacklist[m[1]] == "=":
                            cobra_reaction.upper_bound = 0
                        if base_blacklist[m[1]] == "<" or base_blacklist[m[1]] == "=":
                            cobra_reaction.lower_bound = 0
                    cobra_reaction = modelreaction.copy()
                    cobra_reaction.id = groups[1] + "_" + groups[2] + index
                    if (
                        cobra_reaction.id not in self.model.reactions
                        and cobra_reaction.id not in new_reactions
                    ):
                        new_reactions[cobra_reaction.id] = cobra_reaction
                        new_penalties[cobra_reaction.id] = dict()
                        new_penalties[cobra_reaction.id]["added"] = 1
                        if cobra_reaction.lower_bound < 0:
                            new_penalties[cobra_reaction.id][
                                "reverse"
                            ] = self.parameters["model_penalty"]
                        if cobra_reaction.upper_bound > 0:
                            new_penalties[cobra_reaction.id][
                                "forward"
                            ] = self.parameters["model_penalty"]
                        # Updating metabolites in reaction to new model
                        metabolites = cobra_reaction.metabolites
                        new_stoichiometry = {}
                        for metabolite in metabolites:
                            # Adding new coefficient:
                            new_stoichiometry[local_remap[metabolite.id]] = metabolites[
                                metabolite
                            ]
                            # Zeroing out current coefficients
                            if local_remap[metabolite.id] != metabolite:
                                new_stoichiometry[metabolite] = 0
                        cobra_reaction.add_metabolites(new_stoichiometry, combine=False)
                    elif (
                        cobra_reaction.lower_bound < 0
                        and self.model.reactions.get_by_id(
                            cobra_reaction.id
                        ).lower_bound
                        == 0
                    ):
                        self.model.reactions.get_by_id(
                            cobra_reaction.id
                        ).lower_bound = cobra_reaction.lower_bound
                        self.model.reactions.get_by_id(
                            cobra_reaction.id
                        ).update_variable_bounds()
                        new_penalties[cobra_reaction.id]["reverse"] = self.parameters[
                            "model_penalty"
                        ]
                        new_penalties[cobra_reaction.id]["reversed"] = 1
                    elif (
                        cobra_reaction.upper_bound > 0
                        and self.model.reactions.get_by_id(
                            cobra_reaction.id
                        ).upper_bound
                        == 0
                    ):
                        self.model.reactions.get_by_id(
                            cobra_reaction.id
                        ).upper_bound = cobra_reaction.upper_bound
                        self.model.reactions.get_by_id(
                            cobra_reaction.id
                        ).update_variable_bounds()
                        new_penalties[cobra_reaction.id]["forward"] = model_penalty
                        new_penalties[cobra_reaction.id]["reversed"] = 1

                        # Only run this on new exchanges so we don't readd for all exchanges
        self.modelutl.add_exchanges_for_metabolites(
            new_exchange,
            self.parameters["default_uptake"],
            self.parameters["default_excretion"],
        )
        # Only run this on new demands so we don't readd for all exchanges
        self.modelutl.add_exchanges_for_metabolites(
            new_demand,
            self.parameters["default_uptake"],
            self.parameters["default_excretion"],
            "DM_",
        )
        # Adding all new reactions to the model at once (much faster than one at a time)
        self.model.add_reactions(new_reactions.values())
        return new_penalties

    def extend_model_with_template_metabolites(self, template, index="0"):
        """
        Add all missing template compartment compounds to the model
        :param template:
        :param index:
        :return:
        """
        new_metabolites = {}
        new_exchange = []
        new_demand = []
        for template_compound in template.compcompounds:
            compartment = template_compound.compartment
            compartment_index = "0" if compartment == "e" else index
            cobra_metabolite = template_compound.to_metabolite(compartment_index)
            # cobra_metabolite = self.convert_template_compound(template_compound, compartment_index, template)  # TODO: move function out
            if (
                cobra_metabolite.id not in self.model.metabolites
                and cobra_metabolite.id not in new_metabolites
            ):
                new_metabolites[cobra_metabolite.id] = cobra_metabolite
                # self.model.add_metabolites([cobra_metabolite])
                msid = FBAHelper.modelseed_id_from_cobra_metabolite(cobra_metabolite)
                if msid in self.parameters["auto_sink"]:
                    if msid != "cpd11416" or cobra_metabolite.compartment == "c0":
                        new_demand.append(cobra_metabolite)
                if compartment == "e":
                    new_exchange.append(cobra_metabolite)
        # Adding all metabolites to model prior to adding reactions
        self.model.add_metabolites(new_metabolites.values())

        return new_exchange, new_demand

    # Possible new function to add to the KBaseFBAModelToCobraBuilder to extend a model with a template for gapfilling for a specific index
    def extend_model_with_template_for_gapfilling(self, template, index):
        logger.debug(f"extend model with template: {template}, index: {index}")

        new_reactions = {}
        new_penalties = dict()

        # Adding all metabolites to model prior to adding reactions
        new_exchange, new_demand = self.extend_model_with_template_metabolites(
            template, index
        )

        for template_reaction in template.reactions:
            if template_reaction.reference_id in self.parameters["blacklist"]:
                continue
            cobra_reaction = self.convert_template_reaction(
                template_reaction, index, template, 1
            )  # TODO: move function out
            if template_reaction.reference_id in base_blacklist:
                if (
                    base_blacklist[template_reaction.reference_id] == ">"
                    or base_blacklist[template_reaction.reference_id] == "="
                ):
                    cobra_reaction.upper_bound = 0
                if (
                    base_blacklist[template_reaction.reference_id] == "<"
                    or base_blacklist[template_reaction.reference_id] == "="
                ):
                    cobra_reaction.lower_bound = 0
            new_penalties[cobra_reaction.id] = dict()
            if (
                cobra_reaction.id not in self.model.reactions
                and cobra_reaction.id not in new_reactions
            ):
                # Adding any template reactions missing from the present model
                new_reactions[cobra_reaction.id] = cobra_reaction
                if cobra_reaction.lower_bound < 0:
                    new_penalties[cobra_reaction.id]["reverse"] = (
                        template_reaction.base_cost + template_reaction.reverse_penalty
                    )
                if cobra_reaction.upper_bound > 0:
                    new_penalties[cobra_reaction.id]["forward"] = (
                        template_reaction.base_cost + template_reaction.forward_penalty
                    )
                new_penalties[cobra_reaction.id]["added"] = 1
            elif template_reaction.GapfillDirection == "=":
                # Adjusting directionality as needed for existing reactions
                model_reaction = self.model.reactions.get_by_id(cobra_reaction.id)
                new_penalties[cobra_reaction.id]["reversed"] = 1
                if model_reaction.lower_bound == 0:
                    model_reaction.lower_bound = template_reaction.lower_bound
                    model_reaction.update_variable_bounds()
                    new_penalties[cobra_reaction.id]["reverse"] = (
                        template_reaction.base_cost + template_reaction.reverse_penalty
                    )
                if model_reaction.upper_bound == 0:
                    model_reaction.upper_bound = template_reaction.upper_bound
                    model_reaction.update_variable_bounds()
                    new_penalties[cobra_reaction.id]["forward"] = (
                        template_reaction.base_cost + template_reaction.forward_penalty
                    )
        # Only run this on new exchanges so we don't read for all exchanges
        exchanges = self.modelutl.add_exchanges_for_metabolites(
            new_exchange,
            self.parameters["default_uptake"],
            self.parameters["default_excretion"],
        )
        for ex in exchanges:
            new_penalties[ex.id] = {
                "added": 1,
                "reverse": self.parameters["default_exchange_penalty"],
                "forward": self.parameters["default_exchange_penalty"],
            }

        # Only run this on new demands so we don't readd for all exchanges
        exchanges = self.modelutl.add_exchanges_for_metabolites(
            new_demand,
            self.parameters["default_uptake"],
            self.parameters["default_excretion"],
            "DM_",
        )
        for ex in exchanges:
            new_penalties[ex.id] = {
                "added": 1,
                "reverse": self.parameters["default_exchange_penalty"],
                "forward": self.parameters["default_exchange_penalty"],
            }

        # Adding all new reactions to the model at once (much faster than one at a time)
        self.model.add_reactions(new_reactions.values())
        return new_penalties

    def convert_template_compound(self, template_compound, index, template):
        base_id = template_compound.id.split("_")[0]
        base_compound = template.compounds.get_by_id(base_id)
        new_id = template_compound.id
        new_id += str(index)
        compartment = template_compound.compartment
        compartment += str(index)

        met = Metabolite(
            new_id,
            formula=base_compound.formula,
            name=base_compound.name,
            charge=template_compound.charge,
            compartment=compartment,
        )

        met.annotation[
            "sbo"
        ] = "SBO:0000247"  # simple chemical - Simple, non-repetitive chemical entity.
        met.annotation["seed.compound"] = base_id
        return met

    def convert_template_reaction(
        self, template_reaction, index, template, for_gapfilling=1
    ):
        array = template_reaction.id.split("_")
        base_id = array[0]
        new_id = template_reaction.id
        new_id += str(index)

        lower_bound = template_reaction.lower_bound
        upper_bound = template_reaction.upper_bound

        direction = template_reaction.GapfillDirection
        if for_gapfilling == 0:
            direction = template_reaction.direction

        if direction == ">":
            lower_bound = 0
        elif direction == "<":
            upper_bound = 0

        cobra_reaction = Reaction(
            new_id,
            name=template_reaction.name,
            lower_bound=lower_bound,
            upper_bound=upper_bound,
        )

        object_stoichiometry = {}
        for m, value in template_reaction.metabolites.items():
            metabolite_id = m.id
            template_compound = template.compcompounds.get_by_id(m.id)
            compartment = template_compound.compartment
            if compartment == "e":
                metabolite_id = m.id + "0"
            else:
                metabolite_id = m.id + str(index)
            metabolite = self.model.metabolites.get_by_id(metabolite_id)
            object_stoichiometry[metabolite] = value

        cobra_reaction.add_metabolites(object_stoichiometry)

        cobra_reaction.annotation["sbo"] = "SBO:0000176"  # biochemical reaction
        cobra_reaction.annotation["seed.reaction"] = template_reaction.reference_id

        return cobra_reaction

    def set_media(self, media):
        if self.parameters["base_media"]:
            reaction_exceptions = []
            for mediacpd in media.mediacompounds:
                if not self.parameters["base_media"].find_mediacpd(mediacpd.id):
                    ex_hash = mediacpd.get_mdl_exchange_hash(self.modelutl)
                    for mdlcpd in ex_hash:
                        reaction_exceptions.append(ex_hash[mdlcpd])
            self.modelutl.pkgmgr.getpkg("ElementUptakePkg").build_package(
                {self.parameters["base_media_target_element"]: 1},
                exception_reactions=reaction_exceptions,
            )
        self.modelutl.pkgmgr.getpkg("KBaseMediaPkg").build_package(
            media,
            self.parameters["default_uptake"],
            self.parameters["default_excretion"],
        )

    def binary_check_gapfilling_solution(self, solution=None, flux_values=None):
        if solution is None:
            solution = self.compute_gapfilled_solution()
        if flux_values is None:
            flux_values = self.modelutl.compute_flux_values_from_variables()
        filter = {}
        for rxn_id in solution["reversed"]:
            filter[rxn_id] = solution["reversed"][rxn_id]
        for rxn_id in solution["new"]:
            filter[rxn_id] = solution["new"][rxn_id]
        self.pkgmgr.getpkg("ReactionUsePkg").build_package(filter)
        objcoef = {}
        for rxnid in filter:
            if filter[rxnid] == ">":
                objcoef[self.pkgmgr.getpkg("ReactionUsePkg").variables["fu"][rxnid]] = 1
            if filter[rxnid] == "<":
                objcoef[self.pkgmgr.getpkg("ReactionUsePkg").variables["ru"][rxnid]] = 1
        new_solution = {}
        with self.model:
            # Setting all gapfilled reactions not in the solution to zero
            self.knockout_gf_reactions_outside_solution(solution, flux_values)
            # Setting the objective to be minimization of sum of binary variables
            min_reaction_objective = self.model.problem.Objective(Zero, direction="min")
            self.model.objective = min_reaction_objective
            min_reaction_objective.set_linear_coefficients(objcoef)
            self.model.optimize()
            new_solution = self.compute_gapfilled_solution()
        return new_solution

    def knockout_gf_reactions_outside_solution(self, solution=None, flux_values=None):
        """
        This function is designed to KO all gap filled reactions not included in the solution

        If flux_values is given, the directions that carry flux are kept open instead
        """
        if solution is None:
            solution = self.compute_gapfilled_solution(flux_values)
        directions = {**solution["reversed"], **solution["new"]}
        for rxnobj in self.model.reactions:
            if rxnobj.id in self.gapfilling_penalties:
                keep_reverse = directions.get(rxnobj.id) == "<"
                keep_forward = directions.get(rxnobj.id) == ">"
                if flux_values is not None:
                    keep_reverse = flux_values[rxnobj.id]["reverse"] > zero_threshold
                    keep_forward = flux_values[rxnobj.id]["forward"] > zero_threshold
                if (
                    "reverse" in self.gapfilling_penalties[rxnobj.id]
                    and not keep_reverse
                ):
                    rxnobj.lower_bound = 0
                if (
                    "forward" in self.gapfilling_penalties[rxnobj.id]
                    and not keep_forward
                ):
                    rxnobj.upper_bound = 0
                rxnobj.update_variable_bounds()

    def expansion_test_candidates(self, reaction_list, *condition_lists):
        """Returns the items of reaction_list that reaction_expansion_test may block

        reaction_expansion_test blocks a direction of any candidate whose removal
        lets a test condition pass. Blocking the reaction a condition maximizes
        always lets an is_max_threshold test pass, so a test objective offered as a
        candidate (e.g. the ATP hydrolysis reaction of the ATP tests) can be blocked
        in place of the reactions that actually break the test, which leaves the
        test unable to fail for the rest of gapfilling. Biomass reactions are
        excluded too, as are exchange, demand and sink reactions, which build_package
        already leaves out of original_reactions: KBaseMediaPkg rewrites exchange
        bounds whenever a test condition or media is applied, so blocking one has
        no lasting effect on the gapfilling database.

        Parameters
        ----------
        reaction_list : list<[obj reaction,{>|<}]>
            Candidate reactions and directions
        condition_lists : list<dict>
            Condition lists whose "objective" reactions must not be candidates

        Returns
        -------
        list<[obj reaction,{>|<}]>
            The same items, without the excluded reactions
        """
        objective_ids = set()
        for condition_list in condition_lists:
            for condition in condition_list or []:
                objective = condition.get("objective")
                if isinstance(objective, str):
                    objective_ids.add(objective)
                elif hasattr(objective, "id"):
                    objective_ids.add(objective.id)
        candidates = []
        for item in reaction_list:
            reaction = item[0]
            sbo = reaction.annotation.get("sbo")
            if (
                reaction.id in objective_ids
                or FBAHelper.is_ex(reaction)
                or FBAHelper.is_biomass(reaction)
                or sbo == "SBO:0000629"
                or (isinstance(sbo, list) and "SBO:0000629" in sbo)
            ):
                continue
            candidates.append(item)
        logger.debug(
            "Expansion test candidates: %d of %d", len(candidates), len(reaction_list)
        )
        return candidates

    def find_failing_reactions(self, condition_list, solution):
        """Finds the reactions of a solution that make the model fail a test condition
        Parameters
        ----------
        condition_list : list<dict>
            Conditions to test on the model with no other gapfilled reactions
        solution : dict
            Gapfilling solution to be tested

        Returns
        -------
        list<[obj reaction,{>|<}]>
            Empty if every test passes, None if a test fails even without the solution
        """
        reaction_list = []
        for rxn_type in ["reversed", "new"]:
            for rxnid in solution[rxn_type]:
                reaction_list.append(
                    [self.model.reactions.get_by_id(rxnid), solution[rxn_type][rxnid]]
                )
        reaction_list = self.expansion_test_candidates(reaction_list, condition_list)
        with self.model:
            # Setting all gapfilled reactions not in the solution to zero
            self.knockout_gf_reactions_outside_solution(solution)
            self.reset_objective_minimum(0, False)
            for condition in condition_list:
                condition["change"] = True
            filtered_list = self.modelutl.reaction_expansion_test(
                reaction_list, condition_list
            )
            for condition in condition_list:
                condition["change"] = False
        # Restoring lower bound on biomass constraint
        self.reset_objective_minimum(self.parameters["minimum_obj"])
        if filtered_list is None:
            # reaction_expansion_test's sentinel: a test fails even with every
            # candidate reaction blocked, so no filtering can make it pass
            logger.warning(
                "Gapfilling test conditions cannot be met by any filtering of the solution"
            )
        return filtered_list

    def block_reactions(self, reaction_list):
        """Closes the direction of every item in a list<[obj reaction,{>|<}]>"""
        for item in reaction_list:
            logger.debug("Filtering:" + item[0].id + item[1])
            if item[1] == ">":
                self.model.reactions.get_by_id(item[0].id).upper_bound = 0
            else:
                self.model.reactions.get_by_id(item[0].id).lower_bound = 0

    def run_test_conditions(self, condition_list, solution=None, max_iterations=10):
        if solution is None:
            solution = self.compute_gapfilled_solution()
        filtered_list = self.find_failing_reactions(condition_list, solution)
        if filtered_list is None:
            return None
        if len(filtered_list) > 0:
            if max_iterations > 0:
                logger.warning("Gapfilling test failed " + str(11 - max_iterations))
                # Forcing filtered reactions to zero
                self.block_reactions(filtered_list)
                # Reoptimizing
                if self.model.optimize().status != "optimal":
                    return None
                return self.run_test_conditions(
                    condition_list, None, max_iterations - 1
                )
            return None
        return solution

    def test_gapfill_database(self, active_reactions=None):
        """Tests if the target can reach its minimum objective with every candidate available
        Parameters
        ----------
        active_reactions : list<[string rxn_id,string direction]>
            If given, the forward reactions active in a parsimonious solution are added to it
        """
        self.reset_objective_minimum(0, False)
        self.model.objective = self.original_objective
        self.test_solution = self.model.optimize()
        logger.debug(
            "Objective with gapfill database:"
            + str(self.test_solution.objective_value)
            + "; min objective:"
            + str(self.parameters["minimum_obj"])
        )
        self.reset_objective_minimum(self.parameters["minimum_obj"])
        self.model.objective = self.parameters["gfobj"]
        if (
            self.test_solution.objective_value < self.parameters["minimum_obj"]
            or self.test_solution.status == "infeasible"
        ):
            return False
        if active_reactions is not None:
            # Running pFBA to determine active reactions for nonzero objective
            solution = pfba(self.model)
            for rxn in self.model.reactions:
                if solution.fluxes[rxn.id] > 0:
                    active_reactions.append([rxn.id, ">"])
        return True

    def reset_objective_minimum(self, min_objective, reset_params=True):
        if reset_params and min_objective != 0:
            self.parameters["minimum_obj"] = min_objective
        if "1" not in self.pkgmgr.getpkg("ObjConstPkg").constraints["objc"]:
            self.pkgmgr.getpkg("ObjConstPkg").build_package(min_objective, None)
        if min_objective == 0:
            if self.parameters["minimum_obj"] > 0:
                self.pkgmgr.getpkg("ObjConstPkg").constraints["objc"]["1"].lb = 0
            if self.parameters["minimum_obj"] < 0:
                self.pkgmgr.getpkg("ObjConstPkg").constraints["objc"]["1"].ub = 0
        else:
            if min_objective > 0:
                self.pkgmgr.getpkg("ObjConstPkg").constraints["objc"][
                    "1"
                ].lb = min_objective
            if min_objective < 0:
                self.pkgmgr.getpkg("ObjConstPkg").constraints["objc"][
                    "1"
                ].ub = min_objective

    def filter_database_based_on_tests(
        self,
        test_conditions,
        growth_conditions=None,
        base_filter=None,
        base_target="rxn00062_c0",
        base_filter_only=False,
        all_noncore=True,
        active_reaction_sets=None,
    ):
        """Blocks the reactions that make the model fail a test condition
        Parameters
        ----------
        test_conditions : list<dict>
            Conditions the filtered model must pass
        growth_conditions : list<dict>
            Conditions that must still pass when a reaction of the original model is blocked
        base_filter : dict
            A "gf_filter" attribute from an earlier run, blocked before testing
        base_target : string
            The objective in base_filter whose reactions are blocked
        base_filter_only : bool
            Block the reactions in base_filter and test nothing else
        all_noncore : bool
            Test the noncore reactions of the original model as well as the candidates
        active_reaction_sets : list<list<[string rxn_id,string direction]>>
            Reactions active in each growth condition, used to order the tests
        """
        # Saving the current media
        current_media = self.get_current_media()
        # Clearing element uptake constraints
        self.pkgmgr.getpkg("ElementUptakePkg").clear()
        # Setting the minimal growth constraint to zero
        self.reset_objective_minimum(0, False)
        # Applying base filter
        if base_filter != None:
            for media_id in base_filter:
                if base_target in base_filter[media_id]:
                    for threshold in base_filter[media_id][base_target]:
                        for rxn_id in base_filter[media_id][base_target][threshold]:
                            for direction in base_filter[media_id][base_target][
                                threshold
                            ][rxn_id]:
                                if rxn_id in self.model.reactions:
                                    rxnobj = self.model.reactions.get_by_id(rxn_id)
                                    if direction == ">":
                                        rxnobj.upper_bound = 0
                                    else:
                                        rxnobj.lower_bound = 0
        # Filtering the database of any reactions that violate the specified tests
        filtered_list = []
        if not base_filter_only:
            with self.model:
                rxnlist = []
                rxndict = {}
                for reaction in self.model.reactions:
                    if reaction.id in self.gapfilling_penalties:
                        rxndict[reaction.id] = 1
                        if "reverse" in self.gapfilling_penalties[reaction.id]:
                            rxnlist.append([reaction, "<"])
                        if "forward" in self.gapfilling_penalties[reaction.id]:
                            rxnlist.append([reaction, ">"])
                    elif all_noncore and not self.modelutl.is_core(reaction):
                        rxndict[reaction.id] = 1
                        if reaction.lower_bound < 0:
                            rxnlist.append([reaction, "<"])
                        if reaction.upper_bound > 0:
                            rxnlist.append([reaction, ">"])
                rxnlist = self.expansion_test_candidates(
                    rxnlist, test_conditions, growth_conditions
                )
                logger.debug("Full model: %d", len(self.modelutl.model.reactions))
                logger.debug("Gapfilling count: %d", len(self.gapfilling_penalties))
                logger.debug("Reaction list: %d", len(rxndict))
                filtered_list = self.modelutl.reaction_expansion_test(
                    rxnlist, test_conditions, active_reaction_sets=active_reaction_sets
                )
                if filtered_list is None:
                    # reaction_expansion_test's sentinel: the model fails a test even with every
                    # gapfilling candidate blocked, so no filtering can make the tests pass
                    raise ValueError(
                        "gapfilling test conditions fail even with every gapfilling candidate "
                        "blocked: the model itself violates them (e.g. makes ATP on the empty "
                        "medium) -- check its draft reactions before gapfilling with tests"
                    )
        # Adding base filter reactions to model
        if base_filter != None:
            gf_filter_att = self.modelutl.get_attributes("gf_filter", {})
            for media_id in base_filter:
                media_att = gf_filter_att.setdefault(media_id, {})
                for threshold, rxns in (
                    base_filter[media_id].get(base_target, {}).items()
                ):
                    threshold_att = media_att.setdefault(base_target, {}).setdefault(
                        threshold, {}
                    )
                    for rxn_id in rxns:
                        threshold_att.setdefault(rxn_id, {}).update(rxns[rxn_id])
        # Now constraining filtered reactions to zero
        for item in filtered_list:
            logger.debug("Filtering:" + item[0].id + item[1])
            if item[1] == ">":
                self.model.reactions.get_by_id(item[0].id).upper_bound = 0
            else:
                self.model.reactions.get_by_id(item[0].id).lower_bound = 0
        # Now testing if the gapfilling minimum objective can still be achieved
        if not self.test_gapfill_database():
            # Now we need to restore a minimal set of filtered reactions such that we permit the minimum objective to be reached
            # Restoring the minimum objective constraint
            self.reset_objective_minimum(self.parameters["minimum_obj"])
            new_objective = self.model.problem.Objective(Zero, direction="min")
            filterobjcoef = dict()
            for item in filtered_list:
                rxn = self.model.reactions.get_by_id(item[0].id)
                if item[1] == ">":
                    filterobjcoef[rxn.forward_variable] = item[3]
                    rxn.upper_bound = item[2]
                else:
                    filterobjcoef[rxn.reverse_variable] = item[3]
                    rxn.lower_bound = item[2]
            self.model.objective = new_objective
            new_objective.set_linear_coefficients(filterobjcoef)
            solution = self.model.optimize()
            count = len(filtered_list)
            for item in filtered_list:
                rxn = self.model.reactions.get_by_id(item[0].id)
                if solution.fluxes[rxn.id] > 0.0000001:
                    if item[1] == "<":
                        count += -1
                        rxn.lower_bound = 0
                elif solution.fluxes[rxn.id] < -0.0000001:
                    if item[1] == ">":
                        count += -1
                        rxn.upper_bound = 0
                else:
                    if item[1] == ">":
                        count += -1
                        rxn.upper_bound = 0
                    else:
                        count += -1
                        rxn.lower_bound = 0
            logger.debug("Reactions unfiltered:" + str(count))
            # Checking for model reactions that can be removed to enable all tests to pass
            self.reset_objective_minimum(0, False)
            filtered_list = self.modelutl.reaction_expansion_test(
                self.expansion_test_candidates(
                    self.parameters["original_reactions"],
                    test_conditions,
                    growth_conditions,
                ),
                test_conditions,
                positive_growth=growth_conditions,
            )
            if filtered_list:
                for item in filtered_list:
                    logger.debug("Filtering:" + item[0].id + item[1])
                    if item[1] == ">":
                        self.model.reactions.get_by_id(item[0].id).upper_bound = 0
                    else:
                        self.model.reactions.get_by_id(item[0].id).lower_bound = 0
        # Restoring gapfilling objective function and minimal objective constraint
        self.reset_objective_minimum(self.parameters["minimum_obj"])
        self.model.objective = self.parameters["gfobj"]
        if current_media:
            self.set_media(current_media)
        return True

    def compute_gapfilled_solution(self, flux_values=None):
        if flux_values is None:
            flux_values = self.modelutl.compute_flux_values_from_variables()
        output = {"reversed": {}, "new": {}}
        for reaction in self.model.reactions:
            if reaction.id in self.gapfilling_penalties:
                # Label by net flux: the LP can cycle a reaction (both directions
                # nonzero), and only the net direction is what the model needs
                net_flux = (
                    flux_values[reaction.id]["forward"]
                    - flux_values[reaction.id]["reverse"]
                )
                if (
                    net_flux > zero_threshold
                    and "forward" in self.gapfilling_penalties[reaction.id]
                ):
                    if "added" in self.gapfilling_penalties[reaction.id]:
                        logger.debug(f"New gapfilled reaction: {reaction.id} >")
                        output["new"][reaction.id] = ">"
                    else:
                        logger.debug(f"Reversed gapfilled reaction: {reaction.id} >")
                        output["reversed"][reaction.id] = ">"
                elif (
                    net_flux < -zero_threshold
                    and "reverse" in self.gapfilling_penalties[reaction.id]
                ):
                    if "added" in self.gapfilling_penalties[reaction.id]:
                        logger.debug(f"New gapfilled reaction: {reaction.id} <")
                        output["new"][reaction.id] = "<"
                    else:
                        logger.debug(f"Reversed gapfilled reaction: {reaction.id} <")
                        output["reversed"][reaction.id] = "<"
        return output
