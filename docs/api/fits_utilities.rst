fits_utilities
==============

.. currentmodule:: photozpy.fits_utilities

.. contents::
   :local:
   :depth: 1

update_fits_header
------------------

.. autofunction:: update_fits_header

has_wcs
-------

.. autofunction:: has_wcs

get_wcs
-------

.. autofunction:: get_wcs

MissingWCSError
---------------

.. autoexception:: MissingWCSError

get_fov_center_skycoord
-----------------------

.. autofunction:: get_fov_center_skycoord

create_image_norm
-----------------

.. autofunction:: create_image_norm

ImageStretchName
----------------

.. py:data:: ImageStretchName

   A literal type for the stretch names accepted by :func:`create_image_norm`:
   ``"asinh"``, ``"sqrt"``, ``"log"``, or ``"linear"``.

plot_image
----------

.. autofunction:: plot_image

check_headers
-------------

.. autofunction:: check_headers

correct_headers
---------------

.. autofunction:: correct_headers

map_filters
-----------

.. autofunction:: map_filters

get_header_values
-----------------

.. autofunction:: get_header_values

edit_headers_with_fitsio
------------------------

.. autofunction:: edit_headers_with_fitsio
