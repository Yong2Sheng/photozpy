Telescope and observations
==========================

.. contents::
   :local:
   :depth: 1

Telescope
---------

.. autoclass:: photozpy.Telescope
   :members:

CCD
---

.. autoclass:: photozpy.CCD
   :members:

FilterSet
---------

.. py:class:: photozpy.FilterSet
   :no-typesetting:
   :no-index-entry:

Also available as ``photozpy.FilterSet``.

.. autoclass:: photozpy.telescope.filterset.FilterSet
   :members:

ObservationField
----------------

.. autoclass:: photozpy.ObservationField
   :members:

SourceInfo
----------

.. autoclass:: photozpy.SourceInfo
   :members:

Sources
-------

.. autoclass:: photozpy.Sources
   :members:

FilterMagnitude
---------------

.. autoclass:: photozpy.FilterMagnitude
   :members:

UnknownFilterAliasError
-----------------------

.. autoexception:: photozpy.telescope.filterset.UnknownFilterAliasError

Preset telescopes
-----------------

.. py:data:: photozpy.telescope.SARA_RM

   SARA RM configuration using :data:`~photozpy.telescope.RM_Andor` and
   :data:`~photozpy.telescope.SDSS_PRIMED`.

.. py:data:: photozpy.telescope.SARA_CT

   SARA CT configuration using :data:`~photozpy.telescope.CT_Andor`,
   :data:`~photozpy.telescope.CT_FLI`, and :data:`~photozpy.telescope.SDSS_PRIMED`.

.. py:data:: photozpy.telescope.VIRT

   VIRT configuration using :data:`~photozpy.telescope.VIRT_FLI` and
   :data:`~photozpy.telescope.BESSEL`.

Preset CCDs
-----------

.. py:data:: photozpy.telescope.RM_Andor

   SARA RM Andor iKon-L detector configuration.

.. py:data:: photozpy.telescope.CT_Andor

   SARA CT Andor iKon-L detector configuration.

.. py:data:: photozpy.telescope.CT_FLI

   SARA CT FLI detector configuration.

.. py:data:: photozpy.telescope.VIRT_FLI

   VIRT FLI ProLine PL4240 detector configuration.

Preset filter sets
------------------

.. py:data:: photozpy.telescope.SDSS_PRIMED

   SDSS prime filter definitions and their aliases.

.. py:data:: photozpy.telescope.BESSEL

   Bessell filter definitions and their aliases.

UPPER_LIMIT_ERROR
-----------------

.. py:data:: photozpy.sources.filter_magnitude.UPPER_LIMIT_ERROR
   :value: -99.0 mag

   Sentinel magnitude error used to mark upper limits in :class:`~photozpy.FilterMagnitude`.
