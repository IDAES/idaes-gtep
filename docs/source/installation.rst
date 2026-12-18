Installation
============

IDAES-GTEP needs Python 3.10 or newer.

Instructions for Installing from Github
---------------------------------------
1. Open a terminal and install the gtep repository::

    pip install git+https://github.com/IDAES/idaes-gtep.git

Installing from a Clone
-----------------------
To run the example drivers (``gtep/driver.py`` and
``gtep/driver_from_config.py``), work with the bundled cases, or set up
your own system, clone the repository and install it in editable mode::

    git clone https://github.com/IDAES/idaes-gtep.git
    cd idaes-gtep
    pip install -e .

.. note::

   ``load_prescient`` checks input files against
   ``gtep/data/required_data_files.csv``, which it looks for in the
   parent folder of the case folder (see :ref:`gs_folder_layout`). This
   file is in the repository but is not currently included by
   ``pip install git+https://...``. With that kind of install, download
   it from the repository.

Installing a Solver
-------------------
GTEP models are solved as mixed-integer linear programs, so a MILP
solver is also needed. HiGHS is free and installs with pip::

    pip install highspy

Gurobi, CPLEX, and Xpress also work if they are installed and licensed;
pass the solver name to ``pyomo.environ.SolverFactory``. See
:ref:`config_solve`.