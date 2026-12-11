.. custom label for :ref: on the home page 
.. _installation_prerequisites:


Installation
============

Prerequisites
-------------
Before installing, ensure you have the following:

* Python > = 3.10 < = 3.12
* pip (Python package manager)
* pygraphviz . We recommend installing it via conda:


.. code-block:: bash

    conda install --channel conda-forge pygraphviz


.. _installation_standard:
Standard Installation
---------------------
The easiest way to install **NicheSphere** is directly from `PyPI <https://pypi.org>`_:

.. code-block:: bash

    pip install NicheSphere


Tutorial dependencies
---------------------
The tutorial notebooks also use MuData, LIANA, pyCrossTalkeR, PILOT, gravis
and community-layout. Install them together with **NicheSphere** through the
``tutorial`` extra:

.. code-block:: bash

    pip install "NicheSphere[tutorial]"

The data for all tutorials can be downloaded from `Zenodo <https://doi.org/10.5281/zenodo.22678370>`_.


.. _installation_github:
From GitHub (Development Version)
-----------
If you want to install the latest development version from the source:

.. code-block:: bash

    pip install git+https://github.com/CostaLab/NicheSphere@dev
