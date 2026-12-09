MATLAB and Python correspondence
================================

Python names below assume ``import HGSpy as hgs``.

Species and mixtures
--------------------

.. list-table::
   :header-rows: 1

   * - Calculation
     - MATLAB
     - Python
   * - :ref:`Look up a database index <pair-id>`
     - ``HGSid``
     - ``hgs.id``
   * - :ref:`Search species and mixtures <pair-find>`
     - ``HGSfind``
     - ``hgs.find``
   * - :ref:`Inspect a database entry <pair-print_info>`
     - ``HGSprintInfo``
     - ``hgs.print_info``
   * - :ref:`Register a mixture <pair-add_mixture>`
     - ``HGSaddMixture``
     - ``hgs.add_mixture``
   * - :ref:`Remove a mixture <pair-subt_mixture>`
     - ``HGSsubtMixture``
     - ``hgs.subt_mixture``
   * - :ref:`Expand mixture components <pair-rebuild>`
     - ``HGSrebuild``
     - ``hgs.rebuild``

Thermodynamic properties
------------------------

.. list-table::
   :header-rows: 1

   * - Calculation
     - MATLAB
     - Python
   * - :ref:`Evaluate one species property <pair-single>`
     - ``HGSsingle``
     - ``hgs.single``
   * - :ref:`Evaluate mixture properties <pair-prop>`
     - ``HGSprop``
     - ``hgs.prop``

Equilibrium and expansion
-------------------------

.. list-table::
   :header-rows: 1

   * - Calculation
     - MATLAB
     - Python
   * - :ref:`Find equilibrium at fixed temperature and pressure <pair-eq>`
     - ``HGSeq``
     - ``hgs.eq``
   * - :ref:`Find the adiabatic reaction temperature <pair-tp>`
     - ``HGStp``
     - ``hgs.Tp``
   * - :ref:`Solve an isentropic expansion <pair-isentropic>`
     - ``HGSisentropic``
     - ``hgs.isentropic``
   * - :ref:`Evaluate a nozzle pressure sweep <pair-nozzle>`
     - ``HGSnozzle``
     - ``hgs.nozzle``

Calling differences
-------------------

* MATLAB database indices start at one. Python indices start at zero. Pass
  species names when transferring an example between languages.
* MATLAB returns each requested mixture property as a separate output.
  Python returns a scalar for one requested property and a list for several.
  Omitting the keys returns a list of all nine properties.
* Both reaction temperature functions return temperature, species, amounts and solver status.
  Their sixth input accepts temperature search settings.
* Both isentropic functions take the flow model, outlet constraint and target in
  positions five to seven. The two optional settings that follow control the
  temperature and pressure searches, respectively. Both return temperature,
  species, amounts, the complementary outlet quantity, solver status and
  velocity (m/s). The complementary quantity is Mach number for a prescribed
  pressure and pressure (bar) for a prescribed Mach number.
* Both rebuild functions accept species and amounts and return the expanded
  species and amounts. Mixture addition and removal update the active database
  in place. Python accepts an explicit database through the final keyword
  argument ``hgs_data``.
* In Python, looking up one name returns one index. Looking up a list of names
  returns a list, including for a list containing a single name.

Database and species-level counterparts
---------------------------------------

.. list-table::
   :header-rows: 1

   * - MATLAB
     - Python
     - Usage
   * - ``HGSload``
     - ``HGSData.load``
     - Global database in MATLAB, returned instance in Python.
   * - ``HGSdataDownload``
     - ``data.download``
     - MATLAB writes a MAT file. Python returns a database for explicit saving.
   * - ``HGScp(a, T)``
     - ``hgs.cp(a, T)``
     - Both take NASA polynomial coefficients and temperature in K and return molar Cp in kJ/(mol K). Python's ``HGSData.cp(id, T)`` selects the coefficients for the species and temperature.
   * - ``HGScv(Cp)``
     - ``hgs.cv(Cp)``
     - Both return molar Cv in kJ/(mol K). Python's ``HGSData.cv(id, T)`` also computes Cp from the species data.
   * - ``HGSh(a, T)``
     - ``hgs.h(a, T)``
     - Both take NASA polynomial coefficients and temperature in K and return molar enthalpy in kJ/mol. Python's ``HGSData.h(id, T)`` selects the coefficients for the species and temperature.
   * - ``HGSs(a, T, P, state)``
     - ``hgs.s(a, T, P, state, *, Pref=1.0)``
     - Both return molar entropy in kJ/(mol K) and apply the pressure correction for gases at nonzero pressure.
       MATLAB uses a reference pressure of 1 bar. Python defaults to 1 bar and accepts ``Pref`` by keyword.
       Python's ``HGSData.s(id, T, P, Pref=1.0)`` selects the coefficients and phase for the species.
   * - ``HGSg(S, H, T)``
     - ``hgs.g(S, H, T)``
     - Both return molar Gibbs energy in kJ/mol. Python's ``HGSData.g(id, T, P, Pref=1.0)`` computes entropy and enthalpy for a species.
   * - ``HGSr``
     - ``R``
     - MATLAB initialises a global. Python exports the constant in kJ/(mol K).
   * - ``HGSeqcond``
     - ``hgs.eqcond``
     - Temperature at specified total enthalpy or entropy. Both accept species names or indices and return temperature, species, amounts and solver status.
   * - ``HGSsecant``
     - ``hgs.secant``
     - Bracketed root search. Both accept omitted or partial solver settings with the same defaults. A bracket without a sign change or with a nonfinite residual at an end raises an error. A search fails with flag -1 when the trial value comes within epsx of both bracket ends before the residual meets epsy.
   * - ``HGSparamFmincon``
     - ``hgs_eq.parameters_min``
     - See :ref:`element-balance-constraints` for the solver-specific outputs.
   * - ``HGSmendeliev``
     - ``definitions.Mendeley``
     - Element symbols map to molar masses in g/mol.
   * - ``HGSelements(name)``
     - ``hgs.elements(name)``
     - Both accept one species name or index and return element symbols followed by the corresponding atom counts per molecule, in database order.
   * - ``HGSresetDataBase``
     - ``data.download, HGSData.save``
     - The MATLAB script rebuilds and saves the database. Python separates construction and saving.

.. _element-balance-constraints:

Constraints for Gibbs energy minimisation
-----------------------------------------

Each column of ``Aeq`` represents a species in input order. Each row represents
an element. Its entries count the atoms of that element in each species.
For initial mole amounts ``n0``, the conserved elemental totals are
``beq = Aeq @ n0`` (mol of atoms).

.. list-table::
   :header-rows: 1

   * - Constraint
     - MATLAB (``HGSparamFmincon``)
     - Python (``parameters_min``)
   * - Element conservation
     - ``Aeq`` and ``beq`` impose ``Aeq * n = beq``.
     - The ``linear`` dictionary has type ``eq``. Its function returns
       ``Aeq @ n - beq``, which must be zero.
   * - Species mole amounts
     - ``lb`` is zero for every species. An empty ``ub`` leaves the upper bound open.
     - The SciPy ``bounds`` object sets every lower bound to zero and every upper bound to infinity.
   * - Linear inequalities
     - ``A`` and ``b`` are empty.
     - The solver receives no inequality constraint.
