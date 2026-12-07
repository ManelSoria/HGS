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
  Python returns a list, including when a single property is requested.
* MATLAB returns temperature, species, amounts and status from ``HGStp``.
  Python returns temperature, amounts, species and status from ``hgs.Tp``.
* MATLAB returns temperature, species, amounts, the complementary outlet
  quantity and status from ``HGSisentropic``. Python returns temperature,
  amounts, species, velocity, the complementary quantity and status.
  The complementary quantity is Mach number for a prescribed pressure and
  pressure in bar for a prescribed Mach number.
* MATLAB expands a named mixture into species and amounts. Python also
  takes and returns temperatures. Pass an explicit ``HGSData`` instance
  when several Python calls need to use the same custom mixture.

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
   * - ``HGScp, HGScv``
     - ``HGSData.cp, HGSData.cv``
     - MATLAB takes coefficients or Cp. Python takes a species index and temperature.
   * - ``HGSh, HGSs, HGSg``
     - ``HGSData.h, HGSData.s, HGSData.g``
     - MATLAB takes coefficients or previously computed properties. Python reads coefficients from the database.
   * - ``HGSr``
     - ``R``
     - MATLAB initialises a global. Python exports the constant in kJ/(mol K).
   * - ``HGSeqcond``
     - ``hgs_solver.hgs_solver``
     - Temperature at specified enthalpy or entropy. The Python helper takes species indices.
   * - ``HGSsecant``
     - ``hgs_secant.hgs_secant``
     - Bracketed root search with composition passed through the residual.
   * - ``HGSparamFmincon``
     - ``hgs_eq.parameters_min``
     - MATLAB returns fmincon arrays. Python returns SciPy bounds and an equality constraint.
   * - ``HGSmendeliev``
     - ``definitions.Mendeley``
     - Element symbols map to molar masses in g/mol.
   * - ``HGSelements``
     - ``HGSData``
     - Read element symbols and atom counts from the ena and nat fields for one species.
   * - ``HGSresetDataBase``
     - ``data.download, HGSData.save``
     - The MATLAB script rebuilds and saves the database. Python separates construction and saving.
