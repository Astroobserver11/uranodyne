"""
uranodyne.pipeline.paci — Point-Anchored Coarse Inference / Coarse-Anchor Priors.

Shared provenance machinery for the MWVO wide-angle ISM hub.  Every value or
FITA layer produced anywhere in the wide-angle pipeline carries the ratified
triple:

    Citation  ·  Uncertainty  ·  Anchor Class

Anchor Class taxonomy (Scout -> Anchor -> Propagate workflow):

    MEASURED  a directly measured native-resolution quantity (HI4PI/CO point,
              catalogued flux).  Highest trust.
    SCOUTED   a coarse prior from a low-resolution wide-field product
              (e.g. a SkyView position-cutout) not yet point-confirmed.
    ANCHORED  a SCOUTED value that has since been reconciled against at least
              one MEASURED point and promoted (the CAP posterior anchor).

These strings are written into each FITALayer.extra_header so the class travels
with the data through .fita serialisation and downstream compositing.
"""

from __future__ import annotations
from dataclasses import dataclass
from typing import Optional, Union
import numpy as np

MEASURED = "MEASURED"
SCOUTED  = "SCOUTED"
ANCHORED = "ANCHORED"
_VALID   = {MEASURED, SCOUTED, ANCHORED}

# FITS-header keys (<=8 chars) that carry the triple in every FLUX extension.
KW_CITATION = "CITATION"
KW_UNCERT   = "UNCERTVL"
KW_ANCHOR   = "ANCHORCL"
KW_UNCKIND  = "UNCKIND"    # 'ABS'|'REL'|'MAP'|'UNKNOWN'


@dataclass
class Provenance:
    """The Citation - Uncertainty - Anchor Class triple for one quantity/layer."""
    citation:     str
    uncertainty:  Union[float, str, None] = None   # scalar, note, or 'MAP'
    anchor_class: str = SCOUTED
    unc_kind:     str = "UNKNOWN"                   # 'ABS'|'REL'|'MAP'|'UNKNOWN'

    def __post_init__(self):
        if self.anchor_class not in _VALID:
            raise ValueError(
                f"anchor_class must be one of {_VALID}, got {self.anchor_class!r}")

    def as_header(self) -> dict:
        unc = self.uncertainty
        return {
            KW_CITATION: str(self.citation)[:68],
            KW_UNCERT:   ("MAP" if isinstance(unc, str) else
                          (float(unc) if unc is not None else "UNKNOWN")),
            KW_ANCHOR:   self.anchor_class,
            KW_UNCKIND:  self.unc_kind,
        }


def tag_layer(layer, prov: Provenance, uncert_map: Optional[np.ndarray] = None):
    """Stamp a FITALayer with a Provenance triple in-place; returns the layer.

    If a per-pixel uncertainty map is supplied it is stored on the layer's
    native uncert_data slot and the triple's unc_kind is forced to 'MAP'.
    """
    if uncert_map is not None:
        layer.uncert_data = np.asarray(uncert_map, dtype=np.float32)
        prov.uncertainty = "MAP"
        prov.unc_kind = "MAP"
    layer.extra_header.update(prov.as_header())
    return layer


def promote_to_anchored(layer, anchor_citation: str, residual: Optional[float] = None):
    """Promote a SCOUTED layer to ANCHORED after point-confirmation (CAP step).

    Records the confirming measurement's citation and the anchor residual so the
    promotion is auditable.  A no-op warning is issued if the layer is not SCOUTED.
    """
    cur = layer.extra_header.get(KW_ANCHOR, SCOUTED)
    if cur != SCOUTED:
        import warnings
        warnings.warn(f"promote_to_anchored: layer anchor class is {cur}, not SCOUTED")
    layer.extra_header[KW_ANCHOR] = ANCHORED
    layer.extra_header["ANCHOROF"] = str(anchor_citation)[:68]
    if residual is not None:
        layer.extra_header["ANCHRESD"] = float(residual)
    return layer
