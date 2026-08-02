"""
uranodyne.pipeline — URANODYNE / IrenBLink data acquisition and registration pipeline.

Main entry point: IrenBLink class in irenblink.py

Quick start:
    from uranodyne.pipeline import IrenBLink

    ib = IrenBLink(ra_deg=83.82, dec_deg=-5.39, radius_arcmin=20.0,
                   cache_dir="./skyview_cache")
    ib.fetch()           # download from NASA SkyView
    ib.reproject()       # align to common 1 arcsec/pix WCS
    ib.register()        # sub-pixel correction to 2MASS astrometry
    ib.compose()         # assign blend modes, build FITACube
    ib.save("orion.fita")
    ib.export_products("orion_products/")
"""

from .irenblink import IrenBLink
from .surveys   import ALL_SURVEYS, IRENB_PRESETS, Survey
from .blink     import (
    difference_image, significance_map,
    detect_proper_motion, candidates_to_table,
    build_blink_cube, sort_by_epoch, epoch_pairs,
)
from .hips      import export_hips

__all__ = [
    "IrenBLink",
    "ALL_SURVEYS", "IRENB_PRESETS", "Survey",
    "difference_image", "significance_map",
    "detect_proper_motion", "candidates_to_table",
    "build_blink_cube", "sort_by_epoch", "epoch_pairs",
    "export_hips",
]


# ── MWVO wide-angle ISM hub extensions ──────────────────────────────────────
from . import paci, hi4pi, local_survey, xray_absorption, edenhofer
from .edenhofer      import (EdenhoferCube, DustVolume, foreground_nh,
                             foreground_nh_map, to_distance_shells,
                             graft_outer_shell, confidence_fog_alpha,
                             make_cartesian_provider, lallement_provider)
from .hi4pi          import HI4PICube, stitch_tiles, cutout as hi4pi_cutout
from .local_survey   import (ALL_LOCAL, absorption_inputs,
                             cutout as local_cutout, polarization_layers)
from .xray_absorption import (MultiWavelengthAbsorptionModel, PointAnchor,
                             krige_anchors, co_to_nh2, hi_to_nh, total_gas_nh)

__all__ += [
    "paci", "hi4pi", "local_survey", "xray_absorption",
    "HI4PICube", "stitch_tiles", "hi4pi_cutout",
    "ALL_LOCAL", "absorption_inputs", "local_cutout", "polarization_layers",
    "MultiWavelengthAbsorptionModel", "PointAnchor",
    "edenhofer", "EdenhoferCube", "DustVolume", "foreground_nh",
    "foreground_nh_map", "to_distance_shells", "graft_outer_shell",
    "confidence_fog_alpha", "make_cartesian_provider", "lallement_provider",
    "krige_anchors", "co_to_nh2", "hi_to_nh", "total_gas_nh",
]
