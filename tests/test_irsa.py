"""Offline tests for uranodyne.pipeline.irsa (no network).

Synthetic SPHEREx-like MEFs and frames exercise the reader, the two-mask
rule, wavelength slicing, mosaicking and the tau / emission maps.
Run:  python -m pytest tests/test_irsa.py -q   (from the directory above uranodyne/)
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

astropy = pytest.importorskip("astropy")
pytest.importorskip("reproject")

from astropy.io import fits
from astropy.wcs import WCS
from uranodyne.pipeline import irsa

RA, DEC = 246.48, -24.38  # Rho Oph pilot (config.yaml)


def _celestial_wcs(n: int = 20) -> WCS:
    w = WCS(naxis=2)
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    w.wcs.crval = [RA, DEC]
    w.wcs.crpix = [n / 2 + 0.5, n / 2 + 0.5]
    w.wcs.cdelt = [-irsa.SPHEREX_PIXEL_SCALE_ARCSEC / 3600, irsa.SPHEREX_PIXEL_SCALE_ARCSEC / 3600]
    return w


def _write_l2(path: Path, n: int = 20, with_zodi: bool = True) -> Path:
    hdr = _celestial_wcs(n).to_header()
    # Linear alternate spectral WCS 'W': wavelength runs along x (stand-in for -TAB).
    hdr["WCSAXESW"] = 2
    hdr["CTYPE1W"], hdr["CUNIT1W"] = "WAVE", "um"
    hdr["CRPIX1W"], hdr["CRVAL1W"], hdr["CDELT1W"] = 1.0, 2.50, 0.05
    hdr["CTYPE2W"], hdr["CRPIX2W"], hdr["CRVAL2W"], hdr["CDELT2W"] = "LINEAR", 1.0, 0.0, 1.0
    img = np.full((n, n), 12.0)
    flags = np.zeros((n, n), np.uint32)
    flags[0, 0] = 1 << irsa.FLAG_BITS["HOT"]
    flags[1, 1] = 1 << irsa.FLAG_BITS["SOURCE"]
    hdus = [fits.PrimaryHDU(),
            fits.ImageHDU(img, header=hdr, name="IMAGE"),
            fits.ImageHDU(flags, name="FLAGS"),
            fits.ImageHDU(np.ones((n, n)), name="VARIANCE")]
    if with_zodi:
        hdus.append(fits.ImageHDU(np.full((n, n), 2.0), name="ZODI"))
    fits.HDUList(hdus).writeto(path, overwrite=True)
    return path


def _frame(value: float, wav: float, n: int = 20) -> irsa.SpherexL2Frame:
    return irsa.SpherexL2Frame(
        image=np.full((n, n), value), flags=np.zeros((n, n), np.uint32), variance=None,
        zodi=None, wcs=_celestial_wcs(n), wavelength_um=np.full((n, n), wav), header=None)


def test_two_mask_rule() -> None:
    flags = np.array([1 << irsa.FLAG_BITS["HOT"], 1 << irsa.FLAG_BITS["SOURCE"], 0], np.uint32)
    fit, bkg = irsa.make_masks(flags)
    assert fit.tolist() == [True, False, False]   # SOURCE kept for fits
    assert bkg.tolist() == [True, True, False]    # SOURCE removed for background


def test_background_overmask_fallback() -> None:
    img = np.array([1.0, 2.0, 3.0])
    assert irsa.background_median(img, np.array([True, True, True])) == 2.0
    assert irsa.background_median(img, np.array([False, True, True])) == 1.0


def test_read_l2_zodi_and_wavelength(tmp_path: Path) -> None:
    fr = irsa.read_spherex_l2(_write_l2(tmp_path / "l2.fits"))
    assert np.allclose(fr.image, 10.0) and fr.meta["zodi_subtracted"]
    assert fr.wavelength_um is not None
    assert fr.wavelength_um[0, 0] == pytest.approx(2.50)
    assert fr.wavelength_um[0, 4] == pytest.approx(2.70)
    assert fr.fit_mask[0, 0] and not fr.fit_mask[1, 1] and fr.bkg_mask[1, 1]


def test_read_l2_without_spectral_wcs(tmp_path: Path) -> None:
    p = tmp_path / "plain.fits"
    hdr = _celestial_wcs().to_header()
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(np.ones((20, 20)), hdr, name="IMAGE")]
                 ).writeto(p)
    fr = irsa.read_spherex_l2(p)
    assert fr.wavelength_um is None          # never guessed
    with pytest.raises(ValueError):
        irsa.slice_frame_by_wavelength(fr, 3.0, 3.1)


def test_slice_by_wavelength(tmp_path: Path) -> None:
    fr = irsa.read_spherex_l2(_write_l2(tmp_path / "l2.fits"))
    sl = irsa.slice_frame_by_wavelength(fr, 2.80, 3.00)
    cols = np.where(np.isfinite(sl[5]))[0]
    assert cols.min() == 6 and cols.max() == 10


def test_sigma_clip_mosaic_and_coverage() -> None:
    stack = np.stack([np.full((3, 3), v) for v in [1.0] * 9 + [100.0]])  # one cosmic ray
    stack[:, 0, 0] = np.nan
    mos, cov = irsa.mosaic_sigma_clip(stack)
    assert cov[0, 0] == 0 and np.isnan(mos[0, 0])
    assert mos[1, 1] == pytest.approx(1.0)


def test_feature_map_tau_recovers_known_depth() -> None:
    tau_true = 0.5
    frames = [_frame(10.0 * np.exp(-tau_true), 3.05), _frame(10.0, 2.70), _frame(10.0, 3.60)]
    w = _celestial_wcs()
    res = irsa.feature_map(frames, irsa.FEATURES["H2O"], w, (20, 20))
    assert res["uncorrected"] is True and res["kind"] == "tau"
    assert np.nanmedian(res["map"]) == pytest.approx(tau_true, abs=1e-6)


def test_feature_map_emission_and_fits(tmp_path: Path) -> None:
    frames = [_frame(13.0, 3.28), _frame(10.0, 2.77), _frame(10.0, 3.85)]
    w = _celestial_wcs()
    res = irsa.feature_map(frames, irsa.FEATURES["PAH"], w, (20, 20))
    assert np.nanmedian(res["map"]) == pytest.approx(3.0, abs=1e-6)
    out = irsa.write_feature_fits(res, w, tmp_path / "pah.fits")
    with fits.open(out) as h:
        assert h[0].header["UNCORR"] is True and h["COVERAGE"].data.max() >= 1


def test_cutout_url_and_cache_name() -> None:
    u = irsa.spherex_cutout_url("https://irsa.example/a/b.fits?x=1", RA, DEC, 60.0)
    assert u.startswith("https://irsa.example/a/b.fits?center=246.480000,-24.380000")
    assert "size=1.00000" in u
    assert irsa._cache_name(u).startswith("b_") and irsa._cache_name(u).endswith(".fits")


def test_read_cube(tmp_path: Path) -> None:
    w = WCS(naxis=3)
    w.wcs.ctype = ["RA---TAN", "DEC--TAN", "WAVE"]
    w.wcs.cunit = ["deg", "deg", "um"]
    w.wcs.crval = [RA, DEC, 0.75]
    w.wcs.crpix = [5, 5, 1]
    w.wcs.cdelt = [-0.002, 0.002, 0.0418]
    data = np.arange(irsa.SPHEREX_N_CHANNELS)[:, None, None] * np.ones((1, 10, 10))
    p = tmp_path / "cube.fits"
    fits.PrimaryHDU(data, header=w.to_header()).writeto(p)
    cube, wav, cw = irsa.read_spherex_cube(p)
    assert cube.shape == (102, 10, 10) and wav[0] == pytest.approx(0.75)
    _plane, got = irsa.cube_channel(cube, wav, 3.05)
    assert abs(got - 3.05) < 0.03 and cw.naxis == 2


def test_euclid_footprint_warning_for_rho_oph() -> None:
    b = irsa.galactic_latitude(RA, DEC)
    assert 15 < b < 19
    assert irsa.euclid_footprint_warning(RA, DEC) is not None
    assert irsa.euclid_footprint_warning(150.1, 2.2) is None   # COSMOS, b ~ +42


def test_config_block_defaults() -> None:
    sx = irsa._irsa_cfg({})
    assert sx["collection"] == "spherex_dr1" and sx["cube_collection"] == "spherex_dr1_cube"


def test_dr1_artifact_bits_masked_for_fit_and_background() -> None:
    halo = np.array([1 << irsa.FLAG_BITS["HALO"]], np.uint32)
    fit, bkg = irsa.make_masks(halo)
    assert fit[0] and bkg[0]
    fit_keep, _ = irsa.make_masks(halo, mask_artifacts=False)
    assert not fit_keep[0]


def test_flag_bits_from_header_reads_mskn_and_warns(caplog: pytest.LogCaptureFixture) -> None:
    hdr = fits.Header()
    hdr["MSKN0021"], hdr["MSKD0021"] = "SOURCE", "Pixel mapped to a known source"
    hdr["MSKN0028"] = "HALO"
    hdr["MSKN0030"] = "NEWBIT"
    bits = irsa.flag_bits_from_header(hdr)
    assert bits == {"SOURCE": 21, "HALO": 28, "NEWBIT": 30}
    assert "NEWBIT" in caplog.text and "SOURCE" not in caplog.text


def test_background_tiered_fallback_keeps_detector_mask() -> None:
    img = np.array([1.0, 2.0, 100.0])
    src = 1 << irsa.FLAG_BITS["SOURCE"]
    flags = np.array([src, src, src | (1 << irsa.FLAG_BITS["HOT"])], np.uint32)
    _, bkg = irsa.make_masks(flags)
    assert bkg.all()                                   # SOURCE everywhere (Rho Oph case)
    assert irsa.background_median(img, bkg, flags) == 1.5   # HOT pixel still excluded
    assert irsa.background_median(img, bkg) == 2.0          # no flags -> finite only


def test_wavelength_ignores_sip(tmp_path: Path) -> None:
    p = _write_l2(tmp_path / "sip.fits")
    with fits.open(p, mode="update") as h:
        hd = h["IMAGE"].header
        hd["CTYPE1"], hd["CTYPE2"] = "RA---TAN-SIP", "DEC--TAN-SIP"
        hd["A_ORDER"], hd["B_ORDER"] = 2, 2
        hd["A_2_0"], hd["B_0_2"] = 1e-2, 1e-2           # large distortion
    fr = irsa.read_spherex_l2(p)
    assert fr.wavelength_um[0, 4] == pytest.approx(2.70)  # unaffected by SIP


def test_http_4xx_not_retried(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    import io
    import urllib.error

    calls = []

    def fake_urlopen(url: str, timeout: float = 0) -> None:
        calls.append(url)
        raise urllib.error.HTTPError(url, 422, "Unprocessable", {}, io.BytesIO(b"lacks WCS"))

    monkeypatch.setattr(irsa.urllib.request, "urlopen", fake_urlopen)
    monkeypatch.setattr(irsa.time, "sleep", lambda s: None)
    with pytest.raises(urllib.error.HTTPError):
        irsa.download_cached("https://irsa.example/x.fits", tmp_path, retries=4)
    assert len(calls) == 1


def test_read_cube_hpx_wave_tab(tmp_path: Path) -> None:
    """DR1 cube layout: IMAGE with RA---HPX/DEC--HPX + WAVE-TAB from WCS-WAVE."""
    n = 6
    hdr = fits.Header()
    hdr["WCSAXES"] = 3
    hdr["CTYPE1"], hdr["CTYPE2"], hdr["CTYPE3"] = "RA---HPX", "DEC--HPX", "WAVE-TAB"
    hdr["CRPIX1"], hdr["CRPIX2"], hdr["CRPIX3"] = -15359.5, -25599.5, 1
    hdr["PC1_1"], hdr["PC1_2"] = -0.00274658203125, -0.00274658203125
    hdr["PC2_1"], hdr["PC2_2"] = 0.00274658203125, -0.00274658203125
    hdr["CDELT1"], hdr["CDELT2"], hdr["CDELT3"] = 1.0, 1.0, 1
    hdr["CUNIT1"], hdr["CUNIT2"], hdr["CUNIT3"] = "deg", "deg", "um"
    hdr["CRVAL1"], hdr["CRVAL2"], hdr["CRVAL3"] = 0.0, 0.0, 1
    hdr["PV2_1"], hdr["PV2_2"] = 4.0, 3.0
    hdr["PS3_0"], hdr["PS3_1"], hdr["PS3_2"] = "WCS-WAVE", "WAVELENGTHS", "PLANE"
    hdr["PV3_3"], hdr["PC3_3"] = 1, 1.0
    lam = np.linspace(0.753, 4.988, n).astype(np.float32)
    tab = fits.BinTableHDU.from_columns([
        fits.Column("PLANE", f"{n}J", array=np.arange(1, n + 1)[None, :]),
        fits.Column("WAVELENGTHS", f"{n}E", dim=f"(1,{n})", array=lam.reshape(1, n, 1)),
    ], name="WCS-WAVE")
    img = fits.ImageHDU(np.zeros((n, 8, 8), np.float32), header=hdr, name="IMAGE")
    p = tmp_path / "hpx_cube.fits"
    fits.HDUList([fits.PrimaryHDU(), img, tab]).writeto(p)
    cube, wav, cw = irsa.read_spherex_cube(p)
    assert cube.shape == (n, 8, 8) and cw.wcs.ctype[0] == "RA---HPX"
    assert wav[0] == pytest.approx(0.753, abs=1e-4) and wav[-1] == pytest.approx(4.988, abs=1e-4)


def test_build_feature_maps_one_pass_galactic_grid(tmp_path: Path) -> None:
    tau_true = 0.4
    f_co2, f_pah = irsa.FEATURES_DR1_NARROW["CO2"], irsa.FEATURES_DR1_NARROW["PAH"]
    frames = [_frame(10.0 * np.exp(-tau_true), 4.27), _frame(10.0, f_co2.cont_lo_um),
              _frame(10.0, f_co2.cont_hi_um), _frame(13.0, 3.285),
              _frame(10.0, f_pah.cont_lo_um), _frame(10.0, f_pah.cont_hi_um)]
    w, shape = irsa.galactic_target_wcs(RA, DEC, 1.0)
    assert w.wcs.ctype[0] == "GLON-TAN" and shape == (10, 10)
    res = irsa.build_feature_maps(frames, [f_co2, f_pah], w, shape)
    assert np.nanmedian(res["CO2"]["map"]) == pytest.approx(tau_true, abs=1e-5)
    assert np.nanmedian(res["PAH"]["map"]) == pytest.approx(3.0, abs=1e-5)
    assert np.nanmedian(res["CO2"]["line_wavelength_um"]) == pytest.approx(4.27, abs=1e-5)
    assert res["PAH"]["uncorrected"] is True and res["CO2"]["n_frames"] == 6
    out = irsa.write_feature_fits(res["CO2"], w, tmp_path / "co2.fits")
    with fits.open(out) as h:
        assert {"COVERAGE", "LINE", "CONT_LO", "CONT_HI", "LINE_WAV", "COV_LO", "COV_HI"} \
            <= {x.name for x in h}
    pytest.importorskip("matplotlib")
    png = irsa.write_feature_png(res["PAH"], w, tmp_path / "pah.png")
    assert png.stat().st_size > 1000


def test_rows_for_bands_selects_detectors() -> None:
    from astropy.table import Table

    t = Table({"em_min": [0.75e-6, 2.42e-6, 3.81e-6, 4.41e-6],
               "em_max": [1.10e-6, 3.82e-6, 4.43e-6, 5.01e-6]})
    bands = irsa.feature_bands([irsa.FEATURES_DR1_NARROW["CO2"]])
    kept = irsa.rows_for_bands(t, bands)
    assert len(kept) == 2      # D5 (line, cont_lo, cont_hi start) and D6 (cont_hi 4.40-4.50)
