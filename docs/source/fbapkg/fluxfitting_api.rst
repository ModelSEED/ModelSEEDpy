Flux fitting
--------------------------------------

+++++++++++++++++++++
FluxFittingPkg()
+++++++++++++++++++++

This class fits the fluxes of a model to target values:

.. code-block:: python

 from modelseedpy.fbapkg import FluxFittingPkg
 fluxfit = FluxFittingPkg(model)

- *model* ``cobra.core.model.Model``: the CobraKBase model that will be constrained. The conversion from `standard COBRA models  <https://cobrapy.readthedocs.io/en/latest/autoapi/cobra/core/model/index.html>`_ to CobraKBase models is facilitated by the `cobrakbase` package.

----------------------
build_package()
----------------------

The fitting variables, constraints and objective are created through this function, which replaces any fit built before:

.. code-block:: python

 fluxfit.build_package(parameters)

- *parameters* ``dict``: The parameters that govern how the constraints will be created and implemented into the model. The default dictionary

.. code-block:: json

 {
            "target_flux":{},
            "totalflux":0,
            "set_objective":1,
            "quadratic_formulation":true,
            "multiply_vfit_by_flux":false
 }

can be supplanted in the ``parameters`` argument by listing the ``key`` to be changed with the new ``value``. The ``target_flux`` sub-dictionary specifies the fluxes (``values``) for each reaction ID (``keys``) that will be fitted through this package; IDs that are not in the model are ignored. The other parameters are

- *totalflux*: ``1`` fits forward plus reverse flux to the size of each target, so the direction is free. ``0`` fits the net flux.
- *set_objective*: ``1`` makes the model minimize the fitting error.
- *quadratic_formulation*: ``true`` minimizes squared errors, which needs a solver for quadratic problems, such as Gurobi or CPLEX. ``false`` minimizes absolute errors, which any solver can do.
- *multiply_vfit_by_flux*: ``true`` weights each error by the size of its target.

----------------------
Accessible content
----------------------

The ``FluxFittingPkg`` class contains a couple of accessible content that may be useful for subsequent post-processing or troubleshooting:

- *model* ``cobra.core.model.Model``: The cobrakbase model that possesses the implemented fit.
- *variables* & *parameters* ``dict``: Dictionaries of the linear programming variables and simulation parameters, respectively.
- *pkgmgr* ``modelseedpy.fbapkg.mspackagemanager.MSPackageManager``: The collection of associated classes that are used in the FluxFitting package.
