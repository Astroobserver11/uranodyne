"""
URANODYNE — Multi-wavelength astrophysical analysis and IrenBLink pipeline.

Built on top of the FITA format kernel (fita package).

Quick start
-----------
    from uranodyne.pipeline import IrenBLink

    ib = IrenBLink(ra_deg=299.901, dec_deg=22.721, radius_arcmin=20.0)
    ib.fetch()
    ib.reproject()
    ib.register()
    ib.compose()
    ib.save("m27.fita")
    ib.export_products("m27_products/")

Science tools
-------------
    from uranodyne.calibration import InstrumentDB, FluxCalibrator
    from uranodyne.photometry  import aperture_photometry, stack_photometry
    from uranodyne.sed_analysis import DualSED, export_sed_xlsx
    from uranodyne.export      import plot_dual_sed, animate_stack
"""

from .calibration  import InstrumentDB, FluxCalibrator, get_db, calibration_report
from .photometry   import (
    aperture_photometry, measure_layer, stack_photometry,
    classify_source, yso_bolometric_luminosity,
    query_gaia_parallaxes, constrain_distance,
)
from .sed_analysis import (
    DualSED, luminosity_histogram, bolometric_surface_histogram,
    build_cumulative_header, export_sed_xlsx,
)
from .export       import plot_dual_sed, plot_layer, animate_stack

__version__ = "1.0.0"
__all__ = [
    # calibration
    "InstrumentDB", "FluxCalibrator", "get_db", "calibration_report",
    # photometry
    "aperture_photometry", "measure_layer", "stack_photometry",
    "classify_source", "yso_bolometric_luminosity",
    "query_gaia_parallaxes", "constrain_distance",
    # SED analysis
    "DualSED", "luminosity_histogram", "bolometric_surface_histogram",
    "build_cumulative_header", "export_sed_xlsx",
    # export / visualisation
    "plot_dual_sed", "plot_layer", "animate_stack",
]
