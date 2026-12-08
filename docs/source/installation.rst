Installation
============

From the repository root, add the folder containing the functions and the
packaged database to the MATLAB path. Equilibrium calculations use
``fmincon`` from Optimization Toolbox.

.. code-block:: matlab

   addpath(pwd)
   cp = HGSsingle('O2','cp',300,1);

The result is the molar heat capacity of oxygen in kJ/(mol K). The species
database is included in the repository.

Build the manual
----------------

From the repository root, use Python 3.11 and run

.. code-block:: console

   $ python -m pip install -r requirements_docs.txt
   $ python -m sphinx -W -b html docs/source docs/_build/html


Publish the manual
------------------

Pull requests build the HTML with warnings treated as errors. After a push
to ``main``, the Documentation workflow publishes the built site to the root of
``gh-pages``. In the repository's Pages settings, select **Deploy from a
branch**, then **gh-pages** and **/ (root)**. The workflow needs permission
to write repository contents.
