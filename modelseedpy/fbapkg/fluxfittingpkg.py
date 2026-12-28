# -*- coding: utf-8 -*-

from __future__ import absolute_import

import logging

from cobra.util.context import get_context
from cobra.util.solver import interface_to_str, qp_solvers
from optlang.symbolics import add
from modelseedpy.fbapkg.basefbapkg import BaseFBAPkg

logger = logging.getLogger(__name__)

# Bound on the fitting error, wide enough never to limit a flux
MAX_ERROR = 100000
# Weight of a reaction whose target flux is zero, when errors are weighted by the target
ZERO_FLUX_WEIGHT = 0.0001


# Base class for FBA packages
class FluxFittingPkg(BaseFBAPkg):
    """Fits the fluxes of a model to target values.

    Each fitted reaction gets an error, target - flux. The quadratic formulation has one free
    variable for it, ``vfit``. The linear formulation has two nonnegative ones, and the error is
    ``vfit - vfitr``.
    """

    def __init__(self, model):
        BaseFBAPkg.__init__(
            self,
            model,
            "flux fitting",
            {"vfit": "reaction", "vfitr": "reaction"},
            {"vfitc": "reaction"},
        )

    def build_package(self, parameters):
        """Fit the model to parameters["target_flux"], replacing any fit built before.

        :param parameters: dict with any of
            target_flux: {reaction ID: flux}; IDs that are not in the model are ignored
            totalflux: 1 to fit forward + reverse flux to the size of each target, so that the
                direction is free; 0 to fit the net flux
            set_objective: 1 to make the model minimize the fitting error
            quadratic_formulation: True to minimize squared errors, which needs a solver for
                quadratic problems; False to minimize absolute errors, which any solver can do
            multiply_vfit_by_flux: True to weight each error by the size of its target
        """
        self.validate_parameters(
            parameters,
            [],
            {
                "target_flux": {},
                "totalflux": 0,
                "set_objective": 1,
                "quadratic_formulation": True,
                "multiply_vfit_by_flux": False,
            },
        )
        if self.parameters["set_objective"] == 1:
            self._check_solver()
        packages = [self]
        if self.parameters["totalflux"] == 1:
            packages.append(self.pkgmgr.getpkg("RevBinPkg", 1))
            packages.append(self.pkgmgr.getpkg("TotalFluxPkg", 1))
        for package in packages:
            self._restore_on_context_exit(package)
        self.clear()
        if self.parameters["totalflux"] == 1:
            # Without the binaries, forward and reverse flux could run at once to reach a target
            packages[1].build_package(self.parameters["target_flux"])
            packages[2].build_package(self.parameters["target_flux"], upper_bound=1000)
        for rxnid in self.parameters["target_flux"]:
            if rxnid in self.model.reactions:
                rxnobj = self.model.reactions.get_by_id(rxnid)
                self.build_variable(rxnobj)
                self.build_constraint(rxnobj)
        if self.parameters["set_objective"] == 1:
            self.set_fluxfit_objective()

    def _check_solver(self):
        solver = interface_to_str(self.model.problem)
        if self.parameters["quadratic_formulation"] and solver not in qp_solvers:
            raise ValueError(
                f"The solver {solver} cannot minimize squared errors. Use "
                "quadratic_formulation=False, or a solver for quadratic problems."
            )

    def _restore_on_context_exit(self, package):
        """Inside a ``with model:`` block, make the package forget what it builds there, as the
        model does."""
        context = get_context(self.model)
        if context:
            variables = {kind: dict(v) for kind, v in package.variables.items()}
            constraints = {kind: dict(c) for kind, c in package.constraints.items()}

            def restore():
                package.variables = variables
                package.constraints = constraints

            context(restore)

    def clear(self):
        """Remove the fit from the model."""
        if not self.variables["vfit"]:
            return
        # A ``with model:`` block undoes these steps in reverse order: variables come back before
        # the constraints that use them, and both before the objective. The solver has to be
        # updated after each step, or it removes the variables first.
        fit_variables = [x for kind in self.variables.values() for x in kind.values()]
        objective = self.model.objective
        self.model.objective = self.model.problem.Objective(
            objective.expression.xreplace({x: 0 for x in fit_variables}),
            direction=objective.direction,
            sloppy=True,
        )
        for group in (self.constraints, self.variables):
            self.model.remove_cons_vars(
                [x for kind in group.values() for x in kind.values()]
            )
            self.model.solver.update()
            for kind in group:
                group[kind] = {}

    def set_fluxfit_objective(self):
        """Make the model minimize the fitting error."""
        self._check_solver()
        terms = []
        for rxnid, vfit in self.variables["vfit"].items():
            weight = 1.0  # optlang cannot read a lone square without a coefficient
            if self.parameters["multiply_vfit_by_flux"]:
                weight *= abs(self.parameters["target_flux"][rxnid]) or ZERO_FLUX_WEIGHT
            if self.parameters["quadratic_formulation"]:
                terms.append(weight * vfit**2)
            else:
                terms.append(weight * vfit)
                terms.append(weight * self.variables["vfitr"][rxnid])
        self.model.objective = self.model.problem.Objective(
            add(terms), direction="min", sloppy=True
        )

    def build_variable(self, object):
        lower_bound = -MAX_ERROR
        if not self.parameters["quadratic_formulation"]:
            lower_bound = 0
            BaseFBAPkg.build_variable(self, "vfitr", 0, MAX_ERROR, "continuous", object)
        return BaseFBAPkg.build_variable(
            self, "vfit", lower_bound, MAX_ERROR, "continuous", object
        )

    def build_constraint(self, cobra_obj):
        # vfit(i) - vfitr(i) + v(i) = target(i), where v(i) is the net or the total flux
        target = self.parameters["target_flux"][cobra_obj.id]
        coef = {self.variables["vfit"][cobra_obj.id]: 1}
        if not self.parameters["quadratic_formulation"]:
            coef[self.variables["vfitr"][cobra_obj.id]] = -1
        if self.parameters["totalflux"] == 1:
            coef[self.pkgmgr.getpkg("TotalFluxPkg").variables["tf"][cobra_obj.id]] = 1
            target = abs(target)
        else:
            coef[cobra_obj.forward_variable] = 1
            coef[cobra_obj.reverse_variable] = -1
        return BaseFBAPkg.build_constraint(
            self, "vfitc", target, target, coef, cobra_obj
        )
