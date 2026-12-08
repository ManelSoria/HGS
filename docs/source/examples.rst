Examples
========

Properties of a nitrogen and oxygen mixture
-------------------------------------------

Use 0.8 mol of nitrogen and 0.2 mol of oxygen at 300 K and 1 bar. Doubling
both amounts doubles the total heat capacity in kJ/K. The molar mass in
g/mol stays the same.

.. code-block:: matlab

   species = {'N2','O2'};
   [Mm,Cp] = HGSprop(species,[0.8 0.2],300,1,'Mm','Cp');

Equilibrium at fixed temperature and pressure
---------------------------------------------

Start with one mole of carbon dioxide. Include carbon monoxide and oxygen
as possible products. Each has zero initial moles. The solver conserves
carbon and oxygen while minimising total Gibbs energy at 2500 K and 1 bar.

.. code-block:: matlab

   [species,n,Gmin] = HGSeq({'CO2','CO','O2'},[1 0 0],2500,1);

Worked examples
---------------

* :download:`Ex01_properties.m <../../Examples/Ex01_properties.m>`
* :download:`Ex04_eq_CO2.m <../../Examples/Ex04_eq_CO2.m>`
* :download:`Ex06_adiabatic_flame_T.m <../../Examples/Ex06_adiabatic_flame_T.m>`
* :download:`Ex14_Nozzle_expansion.m <../../Examples/Ex14_Nozzle_expansion.m>`
