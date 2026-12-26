#!/usr/bin/python
# -*- coding: utf-8 -*-
import logging
import cobra
import re
import json
import numpy as np
import pandas as pd
from optlang.symbolics import Zero, add
from modelseedpy.core import FBAHelper  # !!! the import is never used
from modelseedpy.fbapkg.mspackagemanager import MSPackageManager
from modelseedpy.core.msmodelutl import MSModelUtil
from modelseedpy.core.exceptions import GapfillingError
from collections import defaultdict


logger = logging.getLogger(__name__)
logger.setLevel(
    logging.WARNING
)  # When debugging - set this to INFO then change needed messages below from DEBUG to INFO

# The policies of MSGapfill.run_multi_gapfill for more than one media
GAPFILLING_MODES = ("Sequential", "Independent", "Global", "Comprehensive")


class MSGapfill:
    @staticmethod
    def gapfill_count(solution):
        total = 0
        if "new" in solution:
            total += len(solution["new"])
        if "reversed" in solution:
            total += len(solution["reversed"])
        return total

    def __init__(
        self,
        model_or_mdlutl,
        default_gapfill_templates=[],
        default_gapfill_models=[],
        test_conditions=[],
        reaction_scores={},
        blacklist=[],
        atp_gapfilling=False,
        minimum_obj=0.01,
        default_excretion=100,
        default_uptake=0,
        default_target=None,
        base_media=None,
        base_media_target_element="C",
    ):
        # Discerning input is model or mdlutl and setting internal links
        if isinstance(model_or_mdlutl, MSModelUtil):
            self.model = model_or_mdlutl.model
            self.mdlutl = model_or_mdlutl
        else:
            self.model = model_or_mdlutl
            self.mdlutl = MSModelUtil.get(model_or_mdlutl)
        # Setting gapfilling attribute in model utl so link is bidirectional
        if not atp_gapfilling:
            self.mdlutl.gfutl = self
        self.auto_sink = [
            "cpd01042",
            "cpd02701",
            "cpd11416",
            "cpd15302",
            "cpd03091",
        ]  # the cpd11416 compound is filtered during model extension with templates
        # Cloning model to create gapfilling model
        self.gfmodel = cobra.io.json.from_json(cobra.io.json.to_json(self.model))
        self.gfmodel.id = f"{self.model.id}_gf"
        self.gfmodelutl = MSModelUtil.get(self.gfmodel)
        # Getting package manager for gapfilling model
        self.gfpkgmgr = MSPackageManager.get_pkg_mgr(self.gfmodelutl)
        # Setting target from input
        self.default_target = default_target
        if default_target:
            self.gfmodel.objective = self.gfmodel.problem.Objective(
                self.gfmodel.reactions.get_by_id(default_target).flux_expression,
                direction="max",
            )
        # Setting parameters for gapfilling
        self.lp_filename = self.last_solution = None
        self.model_penalty = 1
        self.default_minimum_objective = minimum_obj
        self.default_gapfill_models = default_gapfill_models
        self.default_gapfill_templates = default_gapfill_templates
        self.gapfill_templates_by_index, self.gapfill_models_by_index = {}, {}
        self.gapfill_all_indecies_with_default_templates = True
        self.gapfill_all_indecies_with_default_models = True
        self.blacklist = list(set(blacklist))
        self.test_condition_iteration_limit = 10
        self.test_conditions = test_conditions
        self.reaction_scores = reaction_scores
        self.default_excretion = default_excretion
        self.default_uptake = default_uptake
        self.base_media = base_media
        self.base_media_target_element = base_media_target_element
        self.cumulative_gapfilling = []
        # Building gapfilling package
        self.gfpkgmgr.getpkg("GapfillingPkg").build_package(
            {
                "auto_sink": self.auto_sink,
                "model_penalty": self.model_penalty,
                "default_gapfill_models": self.default_gapfill_models,
                "default_gapfill_templates": self.default_gapfill_templates,
                "gapfill_templates_by_index": self.gapfill_templates_by_index,
                "gapfill_models_by_index": self.gapfill_models_by_index,
                "gapfill_all_indecies_with_default_templates": self.gapfill_all_indecies_with_default_templates,
                "gapfill_all_indecies_with_default_models": self.gapfill_all_indecies_with_default_models,
                "default_excretion": default_excretion,
                "default_uptake": default_uptake,
                "minimum_obj": minimum_obj,
                "blacklist": self.blacklist,
                "reaction_scores": self.reaction_scores,
                "set_objective": 1,
                "base_media": base_media,
                "base_media_target_element": base_media_target_element,
            }
        )

    def _get_target(self, target):
        target = target or self.default_target
        if not target:
            raise ValueError(
                "No gapfilling target: pass target, or default_target to MSGapfill"
            )
        return target

    def test_gapfill_database(
        self, media, target=None, before_filtering=True, active_reactions=None
    ):
        # Testing if gapfilling can work before filtering
        if target:
            self.gfpkgmgr.getpkg("GapfillingPkg").set_base_objective(target, None)
        else:
            target = str(self.gfmodel.objective)
            target = target.split(" ")[0]
            target = target[13:]
        # Setting media
        if media:
            self.gfpkgmgr.getpkg("GapfillingPkg").set_media(media)
        if self.gfpkgmgr.getpkg("GapfillingPkg").test_gapfill_database(
            active_reactions
        ):
            return True
        if self.gfpkgmgr.getpkg("GapfillingPkg").test_solution.status == "infeasible":
            return False
        media_id = media.id if media else "Complete"
        gf_sensitivity = {}
        if target != "rxn00062_c0":
            gf_sensitivity = self.mdlutl.get_attributes("gf_sensitivity", {})
        if media_id not in gf_sensitivity:
            gf_sensitivity[media_id] = {}
        if target not in gf_sensitivity[media_id]:
            gf_sensitivity[media_id][target] = {}
        filter_msg = " "
        note = "FAF"
        if before_filtering:
            filter_msg = " before filtering "
            note = "FBF"
        gf_sensitivity[media_id][target][
            note
        ] = self.mdlutl.find_unproducible_biomass_compounds(target)
        if target != "rxn00062_c0":
            self.mdlutl.save_attributes(gf_sensitivity, "gf_sensitivity")
        logger.warning(
            "No gapfilling solution found"
            + filter_msg
            + "for "
            + media_id
            + " activating "
            + target
        )
        return False

    def test_and_adjust_gapfilling_conditions(
        self, medias, targets, thresholds, prefilter=True
    ):
        """Finds the conditions that can be gapfilled, before and after filtering the database
        Parameters
        ----------
        medias : [MSMedia]
            Media of each condition
        targets : [string]
            Objective reaction of each condition
        thresholds : [double]
            Minimum objective of each condition
        prefilter : bool
            Indicates if the gapfilling database should be filtered using the test conditions

        Returns
        -------
        dict
            The "medias", "targets", "thresholds", "conditions" and "active_reactions" of the
            conditions that can be gapfilled
        """
        output = {
            "medias": [],
            "targets": [],
            "thresholds": [],
            "conditions": [],
            "active_reactions": [],
        }
        logger.debug("Testing unfiltered database")
        for i, media in enumerate(medias):
            active_reactions = []
            self.gfpkgmgr.getpkg("GapfillingPkg").set_base_objective(
                targets[i], thresholds[i]
            )
            if self.test_gapfill_database(
                media,
                targets[i],
                before_filtering=True,
                active_reactions=active_reactions,
            ):
                output["medias"].append(media)
                output["targets"].append(targets[i])
                output["thresholds"].append(thresholds[i])
                output["active_reactions"].append(active_reactions)
                output["conditions"].append(
                    {
                        "media": media,
                        "is_max_threshold": False,
                        "threshold": thresholds[i],
                        "objective": targets[i],
                    }
                )
        # Filtering
        if prefilter:
            logger.debug("Filtering database")
            self.prefilter(
                growth_conditions=output["conditions"],
                active_reaction_sets=output["active_reactions"],
            )
            medias = []
            targets = []
            thresholds = []
            conditions = []
            active_reaction_sets = []
            logger.debug("Testing filtered database")
            for i, media in enumerate(output["medias"]):
                active_reactions = []
                self.gfpkgmgr.getpkg("GapfillingPkg").set_base_objective(
                    output["targets"][i], output["thresholds"][i]
                )
                if self.test_gapfill_database(
                    media,
                    output["targets"][i],
                    before_filtering=False,
                    active_reactions=active_reactions,
                ):
                    medias.append(media)
                    targets.append(output["targets"][i])
                    thresholds.append(output["thresholds"][i])
                    conditions.append(output["conditions"][i])
                    active_reaction_sets.append(active_reactions)
            output["medias"] = medias
            output["targets"] = targets
            output["thresholds"] = thresholds
            output["conditions"] = conditions
            output["active_reactions"] = active_reaction_sets
        return output

    def prefilter(
        self,
        media=None,
        target=None,
        test_conditions=None,
        growth_conditions=None,
        use_prior_filtering=False,
        base_filter_only=False,
        active_reaction_sets=None,
    ):
        """Prefilters the database by removing any reactions that break the test conditions
        Parameters
        ----------
        media : MSMedia
            If given, the filtered database is tested for growth in this media
        target : string
            Objective reaction of that growth test
        test_conditions : [dict]
            List of conditions to be tested when filtering the gapfilling database. If not specified, the test_conditions attribute will be used
        growth_conditions : [dict]
            List of conditions the filtered database must still pass
        use_prior_filtering : bool
            Start by blocking the reactions in the "gf_filter" attribute of the model, saved by an earlier run
        base_filter_only : bool
            Block only those reactions, without testing any other
        active_reaction_sets : [[[string reaction_id, string direction]]]
            Reactions active in each growth condition, used to order the tests

        Returns
        -------
        bool
            False if media is given and the filtered database cannot reach the minimum objective
        """
        if not test_conditions:
            test_conditions = self.test_conditions
        if test_conditions:
            base_filter = None
            if use_prior_filtering:
                base_filter = self.mdlutl.get_attributes("gf_filter", {})
            self.gfpkgmgr.getpkg("GapfillingPkg").filter_database_based_on_tests(
                test_conditions,
                growth_conditions=growth_conditions,
                base_filter=base_filter,
                base_filter_only=base_filter_only,
                active_reaction_sets=active_reaction_sets,
            )
            gf_filter = self.gfpkgmgr.getpkg("GapfillingPkg").modelutl.get_attributes(
                "gf_filter", {}
            )
            base_filter = self.mdlutl.get_attributes("gf_filter", {})
            for media_id in gf_filter:
                base_filter[media_id] = gf_filter[media_id]
        # Testing if gapfilling can work after filtering
        if media:
            return self.test_gapfill_database(media, target, before_filtering=False)
        return True

    def _prepare_database(self, media, target, minimum_obj, prefilter):
        """Sets the objective and media of the gapfilling model, filters its database, and
        returns False if the target cannot reach the minimum objective"""
        gfpkg = self.gfpkgmgr.getpkg("GapfillingPkg")
        gfpkg.set_base_objective(target, minimum_obj)
        # Testing if gapfilling can work before filtering
        if not self.test_gapfill_database(media, target, before_filtering=prefilter):
            return False
        # Filtering
        if prefilter and self.test_conditions:
            growth_condition = {
                "media": media,
                "is_max_threshold": False,
                "threshold": minimum_obj,
                "objective": target,
            }
            self.prefilter(growth_conditions=[growth_condition] if media else None)
            return self.test_gapfill_database(media, target, before_filtering=False)
        return True

    def _write_lp(self, model):
        if self.lp_filename:
            with open(self.lp_filename, "w") as out:
                out.write(str(model.solver))

    def run_gapfilling(
        self,
        media=None,
        target=None,
        minimum_obj=None,
        binary_check=False,
        prefilter=True,
        check_for_growth=True,
    ):
        """Run gapfilling on a single media condition to force the model to achieve a nonzero specified objective
        Parameters
        ----------
        media : MSMedia
            Media in which the model should be gapfilled
        target : string
            Name or expression describing the reaction or combination of reactions to the optimized
        minimum_obj : double
            Value to use for the minimal objective threshold that the model must be gapfilled to achieve
        binary_check : bool
            Indicates if the solution should be checked to ensure it is minimal in the number of reactions involved
        prefilter : bool
            Indicates if the gapfilling database should be prefiltered using the tests provided in the MSGapfill constructor before running gapfilling
        check_for_growth : bool
            Not used: growth is checked when the solution is integrated
        """
        target = self._get_target(target)
        if not minimum_obj:
            minimum_obj = self.default_minimum_objective
        if not self._prepare_database(media, target, minimum_obj, prefilter):
            return None

        # Printing the gapfilling LP file
        self._write_lp(self.gfmodel)

        # Running gapfilling and checking solution
        sol = self.gfmodel.optimize()
        logger.debug(
            f"gapfill solution objective value {sol.objective_value} ({sol.status}) for media {media}"
        )
        if sol.status != "optimal":
            logger.warning("No solution found for %s", media)
            return None

        # Computing solution and ensuring all tests still pass
        self.last_solution = self.gfpkgmgr.getpkg(
            "GapfillingPkg"
        ).compute_gapfilled_solution()
        if self.test_conditions:
            self.last_solution = self.gfpkgmgr.getpkg(
                "GapfillingPkg"
            ).run_test_conditions(
                self.test_conditions,
                self.last_solution,
                self.test_condition_iteration_limit,
            )
            if self.last_solution is None:
                logger.warning(
                    "no solution could be found that satisfied all specified test conditions in specified iterations!"
                )
                return None

        # Running binary check to reduce solution to minimal reaction solution
        if binary_check:
            self.last_solution = self.gfpkgmgr.getpkg(
                "GapfillingPkg"
            ).binary_check_gapfilling_solution()

        # Setting last solution data
        self.last_solution["media"] = media
        self.last_solution["target"] = target
        self.last_solution["minobjective"] = minimum_obj
        self.last_solution["binary_check"] = binary_check
        return self.last_solution

    def run_comprehensive_gapfilling(
        self,
        media,
        target=None,
        minimum_obj=None,
        binary_check=False,
        prefilter=True,
        activation_cap=0.001,
        activation_rxn_filter=None,
    ):
        """Run comprehensive gapfilling: maximize the number of the model's own reactions
        that are simultaneously active (Stage 1), then lock those directions and find the
        minimum-cost database additions that sustain them while still producing biomass
        (Stage 2). Returns a solution dict in the same shape as run_gapfilling, or None.

        Parameters
        ----------
        media : MSMedia
            Complete media in which to perform activation maximization and gapfilling.
        target : string, optional
            Biomass reaction id to maximize; defaults to self.default_target.
        minimum_obj : float, optional
            Minimum biomass threshold; defaults to self.default_minimum_objective.
        binary_check : bool
            If True, post-process Stage 2 solution to ensure minimality.
        prefilter : bool
            If True, prefilter the gapfilling database via test_conditions before
            running. Pass False when caller (run_multi_gapfill) has already prefiltered.
        activation_cap : float
            Upper bound for fra/rra activation variables (default 0.001). A reaction
            direction is considered active when its variable reaches this value.
        activation_rxn_filter : set of str, optional
            If provided, restrict activation maximization to this set of reaction ids
            rather than all original-model reactions. Mainly useful for testing with
            solvers that cannot handle large MILPs (e.g., GLPK with many binary vars).
            In production, leave as None (default) to maximize over all model reactions.
        """
        target = self._get_target(target)
        if not minimum_obj:
            minimum_obj = self.default_minimum_objective
        gfpkg = self.gfpkgmgr.getpkg("GapfillingPkg")
        if not self._prepare_database(media, target, minimum_obj, prefilter):
            return None

        # --- Build activation constraints, filtered to original model's own reactions ---
        # Use reaction ids from self.model (the original, not the candidate-extended gfmodel)
        orig_ids = set(r.id for r in self.model.reactions)
        # Intersect with gfmodel reactions for safety (gfmodel may lack some if bounds were zeroed)
        gfmodel_ids = set(r.id for r in self.gfmodel.reactions)
        rxn_filter = orig_ids & gfmodel_ids
        # Optionally restrict to a subset (e.g. for testing with solvers limited to small MILPs)
        if activation_rxn_filter is not None:
            rxn_filter = rxn_filter & set(activation_rxn_filter)

        rapkg = self.gfpkgmgr.getpkg("ReactionActivationPkg")
        try:
            # build_package also builds RevBinPkg over the same filter, so that a reaction
            # cannot count as active in both directions at once
            rapkg.build_package(rxn_filter=rxn_filter, max_value=activation_cap)

            # --- Stage 1: maximize the number of active native reaction directions ---
            activation_vars = [
                *rapkg.variables["fra"].values(),
                *rapkg.variables["rra"].values(),
            ]
            activation_obj = self.gfmodel.problem.Objective(Zero, direction="max")
            self.gfmodel.objective = activation_obj
            activation_obj.set_linear_coefficients({var: 1 for var in activation_vars})
            sol1 = self.gfmodel.optimize()
            if sol1.status != "optimal":
                logger.warning(
                    "Comprehensive gapfilling Stage 1 infeasible for %s", media
                )
                return None

            # --- Find the active directions, which Stage 2 locks at lb = activation_cap ---
            # Read every Stage 1 primal before changing any bound: Gurobi discards
            # the solution as soon as the model is modified, so reading a primal
            # after the first `var.lb = ...` raises "Unable to retrieve attribute 'X'".
            locked_vars = [
                var for var in activation_vars if var.primal >= activation_cap - 1e-9
            ]
            logger.debug(
                "Comprehensive gapfilling: locked %d activation variables",
                len(locked_vars),
            )

            # --- Stage 2: minimize gapfilling cost under activation locks ---
            self.gfmodel.objective = gfpkg.parameters["gfobj"]
            for iteration in range(self.test_condition_iteration_limit + 1):
                for var in locked_vars:
                    var.lb = activation_cap
                self._write_lp(self.gfmodel)
                sol2 = self.gfmodel.optimize()
                if sol2.status != "optimal":
                    logger.warning(
                        "Comprehensive gapfilling Stage 2 infeasible for %s", media
                    )
                    return None
                self.last_solution = gfpkg.compute_gapfilled_solution()
                # Binary check to reduce to minimal reaction solution
                if binary_check:
                    self.last_solution = gfpkg.binary_check_gapfilling_solution()
                if not self.test_conditions:
                    break
                # Test conditions (ATP safety etc.) apply their own media, in which the
                # locked reactions may be unable to carry flux
                for var in locked_vars:
                    var.lb = 0
                failing = gfpkg.find_failing_reactions(
                    self.test_conditions, self.last_solution
                )
                if failing == []:
                    break
                if failing is None or iteration == self.test_condition_iteration_limit:
                    logger.warning(
                        "Comprehensive gapfilling: no solution satisfying all test conditions"
                    )
                    return None
                gfpkg.block_reactions(failing)
                if media:
                    gfpkg.set_media(media)
        finally:
            # Leaving the gapfilling model as a linear problem without activation locks
            self.gfmodel.objective = gfpkg.parameters["gfobj"]
            rapkg.clear()
            self.gfpkgmgr.getpkg("RevBinPkg").clear()

        self.last_solution["media"] = media
        self.last_solution["target"] = target
        self.last_solution["minobjective"] = minimum_obj
        self.last_solution["binary_check"] = binary_check
        return self.last_solution

    def run_global_gapfilling(
        self,
        medias,
        targets,
        thresholds,
        binary_check=False,
        prefilter=True,
    ):
        """Gapfill all conditions in one linear problem, in which a reaction is paid for once
        however many conditions use it. The test conditions are applied by the prefilter only.
        Parameters
        ----------
        medias : [MSMedia]
            Media of each condition
        targets : [string]
            Objective reaction of each condition
        thresholds : [double]
            Minimum objective of each condition
        binary_check : bool
            Recorded in the solutions, but not applied
        prefilter : bool
            Indicates if the gapfilling database should be prefiltered using the tests provided in the MSGapfill constructor before running gapfilling

        Returns
        -------
        {MSMedia : dict}
            The reactions active in each condition, as run_gapfilling solutions. Conditions that
            cannot be gapfilled are left out. None if no solution was found.
        """
        # Testing if gapfilling can work before and after filtering
        test_output = self.test_and_adjust_gapfilling_conditions(
            medias, targets, thresholds, prefilter=prefilter
        )
        medias = test_output["medias"]
        # If none of the media conditions can be gapfilled, then return None
        if len(medias) == 0:
            return None
        gfpkg = self.gfpkgmgr.getpkg("GapfillingPkg")
        # Adding max flux variables
        gfpkg.create_max_flux_variables()
        # Copying the gapfilling model once per condition
        model_list = []
        for i, media in enumerate(medias):
            gfpkg.set_base_objective(
                test_output["targets"][i], test_output["thresholds"][i]
            )
            gfpkg.set_media(media)
            model_list.append(self.gfmodel.copy())
        self.gfmodel.objective = gfpkg.parameters["gfobj"]
        # Merging all copies into the first, sharing the max flux variables
        merged_model = model_list[0]
        mergpkgmgr = MSPackageManager.get_pkg_mgr(merged_model)
        mergfpkg = mergpkgmgr.getpkg("GapfillingPkg")
        # The copied solver already holds the variables, but this new package does not know them
        mergfpkg.adopt_existing_objects()
        replicationpkg = mergpkgmgr.getpkg("ProblemReplicationPkg")
        replicationpkg.build_package(
            {
                "models": model_list[1:],
                "shared_variable_packages": {"GapfillingPkg": ["rmaxf", "fmaxf"]},
            }
        )
        # Setting the objective
        obj_coef = {}
        for var_type, direction in [("rmaxf", "reverse"), ("fmaxf", "forward")]:
            for rxnid, var in mergfpkg.variables[var_type].items():
                obj_coef[var] = abs(
                    gfpkg.gapfilling_penalties.get(rxnid, {}).get(direction, 0)
                )
        reaction_objective = merged_model.problem.Objective(Zero, direction="min")
        merged_model.objective = reaction_objective
        reaction_objective.set_linear_coefficients(obj_coef)
        self._write_lp(merged_model)

        # Running gapfilling and checking solution
        sol = merged_model.optimize()
        logger.debug(
            f"global gapfill solution objective value {sol.objective_value} ({sol.status})"
        )
        if sol.status != "optimal":
            logger.warning(
                "No global solution found for %s", [media.id for media in medias]
            )
            return None

        # Reading the fluxes of each condition. The max flux variables cannot be used for this:
        # one condition may use a reaction forward and another in reverse
        solutions = {}
        for i, media in enumerate(medias):
            flux_values = {}
            for rxn_id in gfpkg.gapfilling_penalties:
                rxn = merged_model.reactions.get_by_id(rxn_id)
                forward, reverse = rxn.forward_variable, rxn.reverse_variable
                if i > 0:
                    replicated = replicationpkg.variables[str(i - 1)]
                    forward = replicated[forward.name]
                    reverse = replicated[reverse.name]
                flux_values[rxn_id] = {
                    "forward": forward.primal,
                    "reverse": reverse.primal,
                }
            solution = gfpkg.compute_gapfilled_solution(flux_values)
            solution["media"] = media
            solution["target"] = test_output["targets"][i]
            solution["minobjective"] = test_output["thresholds"][i]
            solution["binary_check"] = binary_check
            solutions[media] = solution
        return solutions

    def run_multi_gapfill(
        self,
        media_list,
        target=None,
        minimum_objectives=None,
        default_minimum_objective=None,
        binary_check=False,
        prefilter=True,
        check_for_growth=True,
        simultaneous_gapfilling=False,
        gapfilling_mode=None,
        target_hash=None,
        run_sensitivity_analysis=True,
        integrate_solutions=True,
        remove_unneeded_reactions=True,
    ):
        """Run gapfilling across an array of media conditions
        Parameters
        ----------
        media_list : [MSMedia]
            List of the medias in which the model should be gapfilled
        target : string
            Name or expression describing the reaction or combination of reactions to the optimized
        minimum_objectives : {MSMedia : double - minimum objective value}
            Media-specific minimal objective thresholds that the model must be gapfilled to achieve
        default_minimum_objective : double
            Default value to use for the minimal objective threshold that the model must be gapfilled to achieve
        binary_check : bool
            Indicates if the solution should be checked to ensure it is minimal in the number of reactions involved
        prefilter : bool
            Indicates if the gapfilling database should be prefiltered using the tests provided in the MSGapfill constructor before running gapfilling
        check_for_growth : bool
            Indicates if the growth of the integrated model should be saved in each solution
        simultaneous_gapfilling : bool
            Not implemented: use gapfilling_mode="Global"
        gapfilling_mode : string
            By default (None) the media are gapfilled one by one and the solutions are returned
            without changing the model, and none of the arguments below apply. Otherwise one of:
              - "Sequential": each solution is integrated before the next media is gapfilled, and
                the reactions already added are free from then on. The model grows on every media.
              - "Independent": each media is gapfilled from the original model. The reactions
                added for earlier media are closed before each solution is integrated, so at the
                end the model holds the solution of the last media.
              - "Global": all media are gapfilled in one problem that pays for each reaction once,
                and the model grows on every media.
              - "Comprehensive": like Sequential, but each media is gapfilled with
                run_comprehensive_gapfilling. remove_unneeded_reactions does not apply, because
                the reactions it adds are there to activate others, not for growth.
        target_hash : {MSMedia : string}
            Media-specific targets, used instead of target
        run_sensitivity_analysis : bool
            Save the biomass compounds that depend on each gapfilled reaction in the
            "gf_sensitivity" model attribute
        integrate_solutions : bool
            If False the solutions are integrated into a copy, and the model does not change
        remove_unneeded_reactions : bool
            Remove the gapfilled reactions that no media needs

        Returns
        -------
        {MSMedia : dict}
            The solution of each media. With a gapfilling_mode, media without a solution are left out;
            by default their solution is None.
        """
        if simultaneous_gapfilling:
            raise NotImplementedError(
                "MSGapfill.run_multi_gapfill: simultaneous_gapfilling=True is not "
                'implemented; use gapfilling_mode="Global"'
            )
        if gapfilling_mode not in (None, *GAPFILLING_MODES):
            raise ValueError(
                f"Unknown gapfilling_mode {gapfilling_mode!r}: must be one of "
                f"{', '.join(GAPFILLING_MODES)}"
            )
        if not default_minimum_objective:
            default_minimum_objective = self.default_minimum_objective
        minimum_objectives = minimum_objectives or {}
        thresholds = [
            minimum_objectives.get(media, default_minimum_objective)
            for media in media_list
        ]
        if gapfilling_mode is None:
            solution_dictionary = {}
            for i, media in enumerate(media_list):
                # The filtered database is the same for every media
                solution_dictionary[media] = self.run_gapfilling(
                    media,
                    target,
                    thresholds[i],
                    binary_check,
                    prefilter and i == 0,
                    check_for_growth,
                )
            return solution_dictionary

        target_hash = target_hash or {}
        targets = [
            self._get_target(target_hash.get(media, target)) for media in media_list
        ]
        check_for_growth = check_for_growth or run_sensitivity_analysis
        # If not integrating, working on a copy of the model
        original = self.model, self.mdlutl
        if not integrate_solutions:
            self.model = cobra.io.json.from_json(cobra.io.json.to_json(self.model))
            self.mdlutl = MSModelUtil.get(self.model)
        try:
            if gapfilling_mode == "Global":
                solution_dictionary = self._run_global_mode(
                    media_list,
                    targets,
                    thresholds,
                    binary_check,
                    prefilter,
                    check_for_growth,
                    remove_unneeded_reactions,
                )
            else:
                solution_dictionary = self._run_stepwise_mode(
                    media_list,
                    targets,
                    thresholds,
                    binary_check,
                    prefilter,
                    check_for_growth,
                    remove_unneeded_reactions,
                    gapfilling_mode,
                )
            if run_sensitivity_analysis:
                self._save_sensitivity(solution_dictionary)
        finally:
            self.model, self.mdlutl = original
        return solution_dictionary

    def _run_stepwise_mode(
        self,
        media_list,
        targets,
        thresholds,
        binary_check,
        prefilter,
        check_for_growth,
        remove_unneeded_reactions,
        gapfilling_mode,
    ):
        """Gapfills and integrates one media after the other for run_multi_gapfill"""
        run_gapfilling = self.run_gapfilling
        integration_mode = gapfilling_mode
        if gapfilling_mode == "Comprehensive":
            run_gapfilling = self.run_comprehensive_gapfilling
            integration_mode = "Sequential"
            remove_unneeded_reactions = False
        test_output = self.test_and_adjust_gapfilling_conditions(
            media_list, targets, thresholds, prefilter=prefilter
        )
        gfpkg = self.gfpkgmgr.getpkg("GapfillingPkg")
        solution_dictionary = {}
        cumulative_solution = []
        try:
            for i, media in enumerate(test_output["medias"]):
                solution = run_gapfilling(
                    media,
                    test_output["targets"][i],
                    test_output["thresholds"][i],
                    binary_check,
                    prefilter=False,
                )
                if not solution:
                    continue
                solution_dictionary[media] = self.integrate_gapfill_solution(
                    solution,
                    cumulative_solution=cumulative_solution,
                    link_gaps_to_objective=False,
                    remove_unneeded_reactions=remove_unneeded_reactions,
                    check_for_growth=check_for_growth,
                    gapfilling_mode=integration_mode,
                )
                if integration_mode == "Sequential":
                    # The reactions already added are free for the next media
                    gfpkg.compute_gapfilling_penalties(
                        exclusion_solution=cumulative_solution,
                        reaction_scores=self.reaction_scores,
                    )
                    gfpkg.build_gapfilling_objective_function()
        finally:
            if integration_mode == "Sequential":
                # Restoring the gapfilling objective function
                gfpkg.compute_gapfilling_penalties(reaction_scores=self.reaction_scores)
                gfpkg.build_gapfilling_objective_function()
        return solution_dictionary

    def _run_global_mode(
        self,
        media_list,
        targets,
        thresholds,
        binary_check,
        prefilter,
        check_for_growth,
        remove_unneeded_reactions,
    ):
        """Gapfills all media at once and integrates the result for run_multi_gapfill"""
        solutions = self.run_global_gapfilling(
            media_list,
            targets,
            thresholds,
            binary_check=binary_check,
            prefilter=prefilter,
        )
        if not solutions:
            return {}
        cumulative_solution = []
        for solution in solutions.values():
            for item in self.mdlutl.convert_solution_to_list(solution):
                if not self.mdlutl.find_item_in_solution(cumulative_solution, item):
                    cumulative_solution.append(item)
        self._add_reactions_to_model(cumulative_solution)
        if remove_unneeded_reactions:
            # A reaction is only removed if no media needs it
            unneeded = self.mdlutl.test_solution(
                cumulative_solution,
                [solution["target"] for solution in solutions.values()],
                list(solutions),
                [solution["minobjective"] for solution in solutions.values()],
                remove_unneeded_reactions=True,
            )
            cumulative_solution = [
                item
                for item in cumulative_solution
                if not self.mdlutl.find_item_in_solution(unneeded, item)
            ]
        for media, solution in solutions.items():
            # The solution of each media is what it needs of the reactions that were added
            unneeded = self.mdlutl.test_solution(
                cumulative_solution,
                [solution["target"]],
                [media],
                [solution["minobjective"]],
            )
            solution["new"], solution["reversed"] = {}, {}
            for item in cumulative_solution:
                if not self.mdlutl.find_item_in_solution(unneeded, item):
                    solution[item[2]][item[0]] = item[1]
            self._apply_solution_condition(solution, check_for_growth)
            self.mdlutl.add_gapfilling(solution)
        self._extend_cumulative_gapfilling(cumulative_solution)
        return solutions

    def _save_sensitivity(self, solution_dictionary):
        """Saves the biomass compounds that depend on each gapfilled reaction. A reaction is
        analyzed once per target, in the first media whose solution contains it."""
        sensitivity = {}
        gf_sensitivity = self.mdlutl.get_attributes("gf_sensitivity", {})
        for media, solution in solution_dictionary.items():
            target = solution["target"]
            target_att = gf_sensitivity.setdefault(media.id, {}).setdefault(target, {})
            if not solution["growth"] > 0:
                target_att["failure"] = {}
                continue
            items = self.mdlutl.convert_solution_to_list(solution)
            untested = [
                item for item in items if (target, item[0], item[1]) not in sensitivity
            ]
            if untested:
                self.mdlutl.pkgmgr.getpkg("KBaseMediaPkg").build_package(media)
                result = self.mdlutl.find_unproducible_biomass_compounds(
                    target, untested
                )
                for item in untested:
                    sensitivity[(target, item[0], item[1])] = result[item[0]][item[1]]
            target_att["success"] = {}
            for item in items:
                target_att["success"].setdefault(item[0], {})[item[1]] = sensitivity[
                    (target, item[0], item[1])
                ]
        self.mdlutl.save_attributes(gf_sensitivity, "gf_sensitivity")

    def _add_reactions_to_model(self, items):
        """Opens the direction of each [reaction ID, direction, ...] item in the model, copying
        the reaction from the gapfilling model if the model does not have it"""
        for item in items:
            if item[0] not in self.model.reactions:
                rxn = self.gfmodel.reactions.get_by_id(item[0]).copy()
                self.model.add_reactions([rxn])
                # Only the gapfilled direction is opened below
                rxn.bounds = (0, 0)
            rxn = self.model.reactions.get_by_id(item[0])
            # Setting genes from reaction scores if the reaction has none
            coreid = re.sub(r"_[a-z]\d+$", "", item[0])
            if len(rxn.genes) == 0 and self.reaction_scores.get(coreid):
                scores = {
                    gene: score["probability"] if isinstance(score, dict) else score
                    for gene, score in self.reaction_scores[coreid].items()
                }
                bestgene = max(scores, key=scores.get)
                rxn.gene_reaction_rule = bestgene
                rxn.notes["new_genes"] = bestgene
            if item[1] == ">" and rxn.upper_bound <= 0:
                rxn.upper_bound = 100
            elif item[1] == "<" and rxn.lower_bound >= 0:
                rxn.lower_bound = -100

    def _apply_solution_condition(self, solution, check_for_growth):
        """Leaves the model in the condition it was gapfilled in, and saves its growth there"""
        self.mdlutl.pkgmgr.getpkg("KBaseMediaPkg").build_package(solution["media"])
        self.model.objective = solution["target"]
        self.model.objective.direction = "max"
        if not check_for_growth:
            return
        solution["growth"] = self.model.slim_optimize()
        if np.isnan(solution["growth"]) or (
            solution["growth"] < solution["minobjective"]
        ):
            media_id = solution["media"].id if solution["media"] else "Complete"
            logger.warning(
                f"Integrated gapfilling solution for media {media_id} "
                f"and target {solution['target']} gives objective "
                f"{solution['growth']}, below the minimum {solution['minobjective']}"
            )

    def _extend_cumulative_gapfilling(self, items):
        for item in items:
            if not self.mdlutl.find_item_in_solution(self.cumulative_gapfilling, item):
                self.cumulative_gapfilling.append(item)

    def integrate_gapfill_solution(
        self,
        solution,
        cumulative_solution=None,
        link_gaps_to_objective=True,
        remove_unneeded_reactions=True,
        check_for_growth=True,
        gapfilling_mode="Sequential",
    ):
        """Integrating gapfilling solution into model
        Parameters
        ----------
        solution : dict
            Specifies the reactions to be added to the model to implement the gapfilling solution.
            The reactions that turn out to be unneeded are deleted from it, and "growth" is added.
        cumulative_solution : list
            Optional array to cumulatively track all reactions added to the model when integrating
            multiple solutions, as [reaction ID, direction, "new"|"reversed"]
        link_gaps_to_objective : bool
            Save the biomass compounds that depend on each gapfilled reaction in the
            "gf_sensitivity" model attribute
        remove_unneeded_reactions : bool
            Remove the reactions of this solution that are not needed to reach its minimum objective
        check_for_growth : bool
            Compute the growth of the integrated model, and warn if it is below the minimum
        gapfilling_mode : string
              - "Sequential" (default): integrate the solution on top of cumulative_solution
              - "Independent": first close the reactions in cumulative_solution

        Returns
        -------
        dict
            The gapfilled reactions the model uses in this condition, in the format of solution.
            This includes the reactions in cumulative_solution that the condition needs.
        """
        if gapfilling_mode not in ("Sequential", "Independent"):
            raise ValueError(
                f"Unknown gapfilling_mode {gapfilling_mode!r}: must be Sequential or "
                "Independent"
            )
        if cumulative_solution is None:
            cumulative_solution = []
        if gapfilling_mode == "Independent":
            for item in cumulative_solution:
                rxn = self.model.reactions.get_by_id(item[0])
                if item[1] == ">":
                    rxn.upper_bound = 0
                else:
                    rxn.lower_bound = 0
        list_solution = self.mdlutl.convert_solution_to_list(solution)
        self._add_reactions_to_model(list_solution)
        new_items = [
            item
            for item in list_solution
            if not self.mdlutl.find_item_in_solution(cumulative_solution, item)
        ]
        # Sometimes for whatever reason, the solution includes useless reactions that should be stripped out before saving the final model
        items = list_solution
        unneeded = []
        if remove_unneeded_reactions:
            if gapfilling_mode == "Sequential":
                items = cumulative_solution + new_items
            unneeded = self.mdlutl.test_solution(
                items,
                [solution["target"]],
                [solution["media"]],
                [solution["minobjective"]],
                remove_unneeded_reactions=True,
                do_not_remove_list=cumulative_solution,
            )
        integrated_solution = {**solution, "new": {}, "reversed": {}}
        for item in items:
            if not self.mdlutl.find_item_in_solution(unneeded, item):
                label = item[2] if len(item) > 2 else "new"
                integrated_solution[label][item[0]] = item[1]
        for label in ["new", "reversed"]:
            for rxn_id, direction in list(solution[label].items()):
                if self.mdlutl.find_item_in_solution(unneeded, [rxn_id, direction]):
                    del solution[label][rxn_id]
        for item in new_items:
            if not self.mdlutl.find_item_in_solution(unneeded, item):
                cumulative_solution.append(item)
        self._apply_solution_condition(integrated_solution, check_for_growth)
        if check_for_growth:
            solution["growth"] = integrated_solution["growth"]
        # Adding the gapfilling solution data to the model, which is needed for saving the model in KBase
        self.mdlutl.add_gapfilling(integrated_solution)
        # Testing which gapfilled reactions are needed to produce each reactant in the objective function
        if link_gaps_to_objective:
            media_id = solution["media"].id if solution["media"] else "Complete"
            gf_sensitivity = self.mdlutl.get_attributes("gf_sensitivity", {})
            gf_sensitivity.setdefault(media_id, {}).setdefault(solution["target"], {})[
                "success"
            ] = self.mdlutl.find_unproducible_biomass_compounds(
                solution["target"], cumulative_solution
            )
            self.mdlutl.save_attributes(gf_sensitivity, "gf_sensitivity")
        self._extend_cumulative_gapfilling(cumulative_solution)
        return integrated_solution

    def compute_reaction_weights_from_expression_data(self, omics_data, annoont):
        """Computing reaction weights based on input gene-level omics data
        Parameters
        ----------
        omics_data : pandas dataframe with genes as rows and conditions as columns
            Specifies the reactions to be added to the model to implement the gapfilling solution
        annoont : annoont object
            Contains reaction, feature id, ontologies, probabilities. Restructured into dataframe in function
        Returns :
            A dictionary with Rxns as the keys and calculated result as the value.
        """

        ### Restructure annoont into Dataframe
        rows_list = []
        for reaction, genes in annoont.get_reaction_gene_hash().items():
            for gene, gene_info in genes.items():
                # Initialize the row with 'Gene' and 'Reactions'
                row = {"Gene": gene, "Reactions": reaction}
                # Loop through each evidence in the gene's evidence list
                for evidence in gene_info["evidence"]:
                    # Construct column name from the event and ontology for uniqueness
                    column_name = f"{evidence['ontology']}"
                    if column_name in row:
                        row[column_name] = f"{row[column_name]}, {evidence['term']}"
                    else:
                        row[column_name] = evidence["term"]
                rows_list.append(row)
        restructured_anoot = pd.DataFrame(rows_list)

        ### Integrate Omics, set weights, find indexes for features
        feature_ids_set = set(omics_data["feature_ids"])

        # Find indices where 'Gene' values are in 'feature_ids'
        # isin method returns a boolean series that is True where tbl_supAno['Gene'] is in feature_ids_set
        mask = restructured_anoot["Gene"].isin(feature_ids_set)
        # Get the indices of True values in the mask
        idx_measuredGene = mask[mask].index.tolist()
        # Calculate the dimensions for the measuredGeneScore array
        num_genes = len(restructured_anoot["Gene"])
        num_columns = len(restructured_anoot.columns[2:])
        # Initialize the measuredGeneScore array with zeros
        measuredGeneScore = np.zeros((num_genes, num_columns))
        measuredGeneScore[idx_measuredGene, :] = 1
        num_weights = len(restructured_anoot.columns[3:])
        w = np.repeat(1 / num_weights, num_weights)

        ### Calculate Weights and generate the reaction/weight hash
        num_cols = len(restructured_anoot.columns[2:])
        w = np.full((num_cols, 1), 1 / num_cols)
        p = np.zeros(len(restructured_anoot["Reactions"]))
        # computed_weights is the rxn_hash ({rxn: weight, ...})
        computed_weights = {}

        # Precompute gene reaction lookups
        gene_reaction_lookup = {}
        for idx, row in restructured_anoot.iterrows():
            gene = row["Gene"]
            reaction = row["Reactions"]
            if gene in gene_reaction_lookup:
                gene_reaction_lookup[gene].append(reaction)
            else:
                gene_reaction_lookup[gene] = [reaction]

        for rxn in range(0, len(restructured_anoot)):
            substr_rxns = [rxn for rxn in restructured_anoot["Reactions"][[rxn]]]
            # Get the indices of the rows where the condition is True
            mask = restructured_anoot["Reactions"] == substr_rxns[0]
            idx_gene = mask[mask].index
            nAG = 0
            nMG = 0
            nCG = 0

            if len(idx_gene) > 0:
                # number of genes that map to a reaction
                nAG = len(idx_gene)
                for iGene in range(0, nAG):
                    subset = restructured_anoot.iloc[idx_gene[iGene], 2:].to_numpy()
                    # Checking for non-empty elements in the subset
                    non_empty_check = np.vectorize(lambda x: x is not None and x == x)(
                        subset
                    )
                    # Finding the maximum value between the non-empty check and the corresponding row in measuredGeneScore
                    max_value = np.maximum(
                        non_empty_check, measuredGeneScore[idx_gene[iGene], :]
                    )
                    # Multiplying by the weight and adding to nMG
                    nMG += max(sum((max_value * w)))
                    selected_gene = restructured_anoot["Gene"].iloc[idx_gene[iGene]]

                    # Finding reactions associated with genes that contain the selected gene
                    associated_reactions = gene_reaction_lookup.get(selected_gene, [])

                    # Checking if there are more than one unique reactions
                    if len(associated_reactions) > 1:
                        nCG += 1

                p[rxn] = (nMG / nAG) * (1 / (1 + (nCG / nAG)))

            # Add item to output rxn hash dictionary
            computed_weights[restructured_anoot.iloc[rxn, 0]] = p[rxn]

        return computed_weights

    @staticmethod
    def gapfill(
        model,
        media=None,
        target_reaction="bio1",
        default_gapfill_templates=[],
        default_gapfill_models=[],
        test_conditions=[],
        reaction_scores={},
        blacklist=[],
    ):
        gapfiller = MSGapfill(
            model,
            default_gapfill_templates,
            default_gapfill_models,
            test_conditions,
            reaction_scores,
            blacklist,
        )
        gfresults = gapfiller.run_gapfilling(media, target_reaction)
        return gapfiller.integrate_gapfill_solution(gfresults)
