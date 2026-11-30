#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon May 18 01:23:39 2026

@author: shengyong
"""

from datetime import date

import astropy.units as u

from .ccd import CCD

RM_Andor = CCD(
    name="RM Andor Ikon-L",
    gain=1.0 * u.electron / u.adu,
    rdnoise=6.3 * u.electron / u.pix,
    valid_from=date(2016, 1, 1),
    native_pixel_scale=0.34 * u.arcsec / u.pix,
)

CT_Andor = CCD(
    name="CT Andor Ikon-L",
    gain=1.0 * u.electron / u.adu,
    rdnoise=7.1 * u.electron / u.pix,
    valid_from=date(2021, 1, 1),
    native_pixel_scale=0.34 * u.arcsec / u.pix,
)

CT_FLI = CCD(
    name="CT FLI",
    gain=2.0 * u.electron / u.adu,
    rdnoise=(9.7 * 2.0) * u.electron / u.pix,
    valid_from=date(2015, 1, 1),
    valid_to=date(2020, 12, 31),
    native_pixel_scale=0.61 * u.arcsec / u.pix,
)

# Geometry, nominal gain and full well: https://flicamera.com/spec_sheets/archive/PL4240.pdf
# The 2026-05-02 VIRT flats give 1.347 e-/ADU. Its bias pairs give 9.09 ADU RMS,
# or 12.3 e- at the adopted gain, used provisionally for testing. A 37-night
# check gives a median of 12.4 e- and confirms this CCD from 2026-02-10.
# The pixel scale comes from the unbinned FITS headers.
VIRT_FLI = CCD(
    name="VIRT FLI ProLine PL4240",
    gain=1.35 * u.electron / u.adu,
    rdnoise=12.3 * u.electron / u.pix,
    valid_from=date(2026, 2, 10),
    native_pixel_scale=0.535 * u.arcsec / u.pix,
    nx=2048,
    ny=2048,
    full_well=100_000 * u.electron,
)
