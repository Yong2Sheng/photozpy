Workflows
=========

Optical photometry
------------------

#. Describe the instrument and pointings with ``Telescope``,
   ``ObservationField``, and ``SourceInfo``. Organize the FITS files into
   ``ImageCollectionGroup`` collections and review the individual images.
#. Correct FITS headers, combine calibration frames, and apply bias, dark, and
   flat corrections to Light frames. Clean cosmic rays and inspect the results
   before registration.
#. Register the Light frames to one reference image per field. Combine the
   registered images by field and filter, solve their WCS, and measure their
   stellar FWHM.
#. Match catalog standards, generate apertures and sky annuli, and review the
   regions in DS9. Measure instrumental magnitudes and apply the zero point
   for each filter to the science targets.

Follow the :doc:`tutorials/Photometry_Pipeline` notebook end to end or use the
:doc:`tutorials/Photometry` guide for the measurement and calibration steps.

Time-series photometry
----------------------

Keep the quality-reviewed individual exposures before making a single science
stack. ``LightCurvePlan`` assigns exposure midpoints to time bins by field,
source, and filter. Each occupied bin uses its single exposure or a stack
of its members. Prepare and review the regions before measuring calibrated
photometry. The :doc:`tutorials/Light_Curve_Analysis_Pipeline` notebook steps
through the plan, inspection, and measurement.

Swift/UVOT
----------

The ``photozpy.swiftz`` package provides tools for querying and downloading
UVOT observations, combining exposures, and generating DS9 regions. The
Swift classes are listed in the :doc:`api/index`.

.. toctree::
   :maxdepth: 1
   :titlesonly:
   :caption: Stage guides

   tutorials/HeaderCorrection
   tutorials/Reduction
   tutorials/Artifacts
   tutorials/Registration
   tutorials/PlateSolving
   tutorials/FWHM
   tutorials/Sources
   tutorials/Photometry
