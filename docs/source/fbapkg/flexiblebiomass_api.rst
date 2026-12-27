Flexible biomass
--------------------------------------

+++++++++++++++++++++
FlexibleBiomassPkg()
+++++++++++++++++++++

This class lets the composition of the biomass reaction change within limits:

.. code-block:: python

 from modelseedpy.fbapkg import FlexibleBiomassPkg
 flexbio = FlexibleBiomassPkg(model)

- *model* ``cobra.core.model.Model``: the CobraKBase model that will be constrained. The conversion from `standard COBRA models  <https://cobrapy.readthedocs.io/en/latest/autoapi/cobra/core/model/index.html>`_ to CobraKBase models is facilitated by the `cobrakbase` package.

----------------------
build_package()
----------------------

The drain reactions, their constraints and the objective are created through this function:

.. code-block:: python

 flexbio.build_package(parameters)

- *parameters* ``dict``: The parameters that govern how the constraints be created and implemented into the model. The only require ``key:value`` entry is specifying the ``bio_rxn_id`` of the biomass reaction. The default dictionary

.. code-block:: json

 {
            "flex_coefficient":[-1,1],
            "use_rna_class":[-1,1],
            "use_dna_class":[-1,1],
            "use_protein_class":[-1,1],
            "use_energy_class":[-1,1],
            "add_total_biomass_constraint":true,
            "set_min_flex_biomass_objective":true
 }

can be supplanted in the ``parameters`` argument by listing the ``key`` to be changed with the new ``value``.

- *flex_coefficient*: how far each compound may move, as fractions of its biomass coefficient. ``1`` lets it be left out entirely, and ``-1`` lets it double.
- *use_rna_class*, *use_dna_class*, *use_protein_class*, *use_energy_class*: the same for each class, whose compounds then move together. ``None`` lets the compounds of the class move one by one instead.
- *add_total_biomass_constraint*: keeps the weight of the biomass constant.
- *set_min_flex_biomass_objective*: **replaces the objective of the model** with one that changes the composition as little as possible. ``set_min_flex_biomass_objective()`` does the same later.

----------------------
Accessible content
----------------------

The ``FlexibleBiomassPkg`` class contains a couple of accessible content that may be useful for subsequent post-processing or troubleshooting:

- *model* ``cobra.core.model.Model``: The cobrakbase model that possesses the implemented drain reactions.
- *variables* & *parameters* ``dict``: Dictionaries of the linear programming variables and simulation parameters, respectively.
