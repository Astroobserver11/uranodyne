"""
uranodyne.plugins — viewer and export integrations.

  samp_ds9    : SAO DS9 via SAMP (Windows-native, no XPA compilation needed)
  ds9         : SAO DS9 via XPA / pyds9 (Linux/Mac)
  qfitsview   : qFITSView / FITS Liberator helpers
"""
# samp_ds9 is the recommended DS9 bridge on Windows
from .samp_ds9 import send_to_ds9_samp, send_fita_to_ds9_samp, monitor_cursor_sed
