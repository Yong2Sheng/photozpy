Installation
============

Create the Python 3.11 Conda environment from the repository and install
photozpy in editable mode:

.. code-block:: bash

   git clone https://github.com/Yong2Sheng/photozpy.git
   cd photozpy
   conda env create -f environment.yml -n photozpy
   conda activate photozpy
   python -m pip install -e . --no-deps

Open notebooks with ``jupyter lab`` from the active environment. Prepare a
working copy of your observation images and set the data and catalog paths
in the notebook before running its cells.

External tools
--------------

* Install SAOImage DS9 for interactive image and region review. The Conda
  environment supplies the XPA commands. With DS9 open, use
  ``xpaget ds9 version`` to check the connection.
* Install Astrometry.net and indexes matched to your field of view for local
  plate solving. Verify that ``solve-field --version`` succeeds from the
  activated environment. The online solver uses an Astrometry.net account.

See the `repository installation guide
<https://github.com/Yong2Sheng/photozpy#installation>`_ for macOS setup,
SARA index selection, and a FITS-level solver check.
