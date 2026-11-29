"""Offline tests for uranodyne.pipeline.spherex_maps (synthetic frames, no network)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("reproject")
pytest.importorskip("scipy")

from uranodyne.pipeline import irsa, spherex_maps

RA, DEC = 246.48, -24.38


def _frame(value: float | np.ndarray, lam: float, wcs, shape) -> irsa.SpherexL2Frame:
    img = np.broadcast_to(np.asarray(value, float), shape).copy()
    return irsa.SpherexL2Frame(image=img, flags=np.zeros(shape, np.uint32), variance=None,
                               zodi=None, wcs=wcs, wavelength_um=np.full(shape, lam),
                               header=None)


def test_target_grid_galactic_odd_and_centred() -> None:
    w, shape = spherex_maps.target_grid(RA, DEC, 120.0)
    assert shape[0] == shape[1] and shape[0] % 2 == 1
    assert shape[0] == pytest.approx(120 * 60 / irsa.SPHEREX_PIXEL_SCALE_ARCSEC, abs=2)
    assert w.wcs.ctype[0] == "GLON-TAN"
    x, y = w.world_to_pixel_values(*w.wcs.crval)
    assert x == pytest.approx((shape[1] - 1) / 2) and y == pytest.approx((shape[0] - 1) / 2)


def test_dr1_band_fixes() -> None:
    co2 = irsa.FEATURES_DR1_NARROW["CO2"]
    lo = spherex_maps.feature_bands(co2)["cont_lo"]
    assert not (lo.lo_um <= 4.052 <= lo.hi_um)          # Br-alpha excluded
    assert irsa.FEATURES_DR1_NARROW["PAH"].band_um == (3.24, 3.34)


def test_stream_two_pass_recovers_tau_and_clips_outlier(monkeypatch, tmp_path) -> None:
    wcs, shape = spherex_maps.target_grid(RA, DEC, 4.0)
    co2 = irsa.FEATURES_DR1_NARROW["CO2"]
    tau = 0.5
    frames = {}
    specs = [(10 * np.exp(-tau), 4.27)] * 3 + [(500.0, 4.27)] + \
            [(10.0, 3.95)] * 3 + [(10.0, 4.45)] * 3
    for i, (v, lam) in enumerate(specs):
        frames[str(tmp_path / f"f{i}.fits")] = _frame(v, lam, wcs, shape)
    # make the outlier only one pixel-row so the clip has a population to compare to
    out = frames[str(tmp_path / "f3.fits")]
    out.image[:] = 10 * np.exp(-tau)
    out.image[2, 2] = 500.0
    monkeypatch.setattr(irsa, "read_spherex_l2", lambda p: frames[str(p)])
    bands = list(spherex_maps.feature_bands(co2).values())
    mos = spherex_maps.accumulate_bands([Path(p) for p in frames], bands, wcs, shape)
    line = mos["CO2_line"]
    assert int(line["coverage"][5, 5]) == 4
    assert line["mosaic"][2, 2] == pytest.approx(10 * np.exp(-tau), rel=1e-6)  # clipped
    assert np.nanmedian(line["lambda"]) == pytest.approx(4.27)
    prod = spherex_maps.feature_product(co2, mos)
    assert np.nanmedian(prod["map"]) == pytest.approx(tau, abs=1e-6)
    assert prod["uncorrected"] is True


def test_fetch_reuses_full_frames_and_cache(monkeypatch, tmp_path) -> None:
    from astropy.table import Table

    urls = [f"https://irsa.example/dr1/level2_A{i}D5_spx_l2b-v27.fits" for i in range(3)]
    table = Table({"access_url": urls, "energy_bandpassname": ["SPHEREx-D5"] * 3,
                   "obs_id": ["A0", "A1", "A2"]})
    raw = tmp_path / "raw data"
    raw.mkdir()
    local = tmp_path / "old" / "level2_A0D5_spx_l2b-v27.fits"
    local.parent.mkdir()
    local.write_bytes(b"x")
    cached_url = irsa.spherex_cutout_url(urls[1], RA, DEC, 126.0)
    (raw / irsa._cache_name(cached_url)).write_bytes(b"y")
    monkeypatch.setattr(spherex_maps, "_is_full_frame", lambda p: True)
    calls = []

    def fake_dl(url, cache_dir, retries=4):
        calls.append(url)
        p = Path(cache_dir) / irsa._cache_name(url)
        p.write_bytes(b"z")
        return p

    monkeypatch.setattr(irsa, "download_cached", fake_dl)
    index = spherex_maps.index_local_l2([tmp_path / "old"])
    recs = spherex_maps.fetch_field_frames(table, RA, DEC, 126.0, raw, index, workers=2)
    assert [r["source"] for r in recs] == ["reused-full-frame", "reused-cutout", "downloaded"]
    assert len(calls) == 1 and local.exists()          # nothing deleted


def test_no_overlap_is_remembered(monkeypatch, tmp_path) -> None:
    import io
    import urllib.error

    from astropy.table import Table

    url = "https://irsa.example/dr1/level2_B0D6_spx_l2b-v27.fits"
    table = Table({"access_url": [url], "energy_bandpassname": ["SPHEREx-D6"],
                   "obs_id": ["B0"]})
    calls = []

    def dl_422(u, cache_dir, retries=4):
        calls.append(u)
        raise urllib.error.HTTPError(u, 422, "x", {}, io.BytesIO(b"Arrays do not overlap"))

    monkeypatch.setattr(irsa, "download_cached", dl_422)
    r1 = spherex_maps.fetch_field_frames(table, RA, DEC, 126.0, tmp_path, {}, workers=1)
    r2 = spherex_maps.fetch_field_frames(table, RA, DEC, 126.0, tmp_path, {}, workers=1)
    assert r1[0]["source"] == r2[0]["source"] == "no-overlap"
    assert len(calls) == 1                              # second run did not ask IRSA again


def _mos_for(feat, line_mosaic, coverage, lam):
    b = spherex_maps.feature_bands(feat)
    flat = np.ones_like(line_mosaic)
    return {b["line"].name: {"mosaic": line_mosaic, "coverage": coverage, "lambda": lam},
            b["cont_lo"].name: {"mosaic": flat, "coverage": coverage, "lambda": lam},
            b["cont_hi"].name: {"mosaic": flat, "coverage": coverage, "lambda": lam}}


def test_striping_verdicts() -> None:
    feat = irsa.FEATURES_DR1_NARROW["CO2"]
    n = 200
    _yy, xx = np.mgrid[0:n, 0:n]
    stripes = (xx // 6) % 2                      # 6-px stripes
    rng = np.random.default_rng(1)
    noise = rng.normal(0, 0.01, (n, n))
    # banding: tau tracks the sampled-wavelength offset, coverage flat
    lam = 4.27 + 0.03 * stripes
    cov = np.full((n, n), 4)
    prod = {"map": 0.5 - 2.0 * np.abs(lam - 4.27) + noise}
    d = spherex_maps.striping_diagnostics(feat, prod, _mos_for(feat, prod["map"], cov, lam))
    assert d["verdict"].startswith("banding"), d
    # coverage: tau tracks the number of samples, wavelength flat
    lam2 = np.full((n, n), 4.27) + rng.normal(0, 1e-4, (n, n))
    cov2 = 2 + 2 * stripes
    prod2 = {"map": 0.5 + 0.1 * cov2 + noise}
    d2 = spherex_maps.striping_diagnostics(feat, prod2, _mos_for(feat, prod2["map"], cov2, lam2))
    assert d2["verdict"].startswith("coverage")


def test_solve_offsets_recovers_frame_offsets() -> None:
    rng = np.random.default_rng(2)
    sky = rng.normal(5.0, 1.0, (30, 30))
    true = {"a": 0.0, "b": 1.5, "c": -0.7}
    samples = {}
    for i, (k, o) in enumerate(true.items()):
        x = sky + o
        x[:, : 5 * i] = np.nan                       # partial, staggered overlap
        samples[k] = x
    got = spherex_maps.solve_offsets(samples)
    rel = {k: got[k] - got["a"] for k in got}
    assert rel["b"] == pytest.approx(1.5, abs=1e-6)
    assert rel["c"] == pytest.approx(-0.7, abs=1e-6)


def test_background_matching_removes_frame_stripes(monkeypatch, tmp_path) -> None:
    wcs, shape = spherex_maps.target_grid(RA, DEC, 8.0)
    ny, nx = shape
    _yy, xx = np.mgrid[0:ny, 0:nx]
    sky = 10.0 + 0.01 * xx
    frames = {}
    # three frames tile the field in vertical strips with overlaps, each with an offset
    for i, (x0, x1, off) in enumerate([(0, nx * 2 // 3, 0.0), (nx // 3, nx, 2.0),
                                        (0, nx, -1.0)]):
        img = sky + off
        img[:, :x0] = np.nan
        img[:, x1:] = np.nan
        if i == 2:
            img[: ny // 2] = np.nan
        fr = _frame(img, 4.27, wcs, shape)
        fr.image = img
        frames[str(tmp_path / f"s{i}.fits")] = fr
    monkeypatch.setattr(irsa, "read_spherex_l2", lambda p: frames[str(p)])
    band = [spherex_maps.Band("t", 4.2, 4.3)]
    paths = [Path(p) for p in frames]
    raw = spherex_maps.accumulate_bands(paths, band, wcs, shape, match_offsets=False)["t"]
    fix = spherex_maps.accumulate_bands(paths, band, wcs, shape, match_offsets=True,
                                        offset_bin=4)["t"]
    inner = (slice(5, ny - 5), slice(5, nx - 5))
    res_raw = np.nanstd((raw["mosaic"] - sky)[inner])
    res_fix = np.nanstd((fix["mosaic"] - sky)[inner])
    assert res_fix < 0.1 * res_raw


def _stack_frames(monkeypatch, tmp_path, values, wcs, shape, lam=4.27):
    frames = {}
    for i, v in enumerate(values):
        frames[str(tmp_path / f"m{i}.fits")] = _frame(v, lam, wcs, shape)
    monkeypatch.setattr(irsa, "read_spherex_l2", lambda p: frames[str(p)])
    return [Path(p) for p in frames]


def test_three_samples_use_median_not_biased_clip(monkeypatch, tmp_path) -> None:
    wcs, shape = spherex_maps.target_grid(RA, DEC, 4.0)
    rng = np.random.default_rng(3)
    true = 10.0
    vals = [true + rng.normal(0, 0.5, shape) for _ in range(3)]   # symmetric noise
    paths = _stack_frames(monkeypatch, tmp_path, vals, wcs, shape)
    band = [spherex_maps.Band("t", 4.2, 4.3)]
    m = spherex_maps.accumulate_bands(paths, band, wcs, shape, match_offsets=False)["t"]
    assert int(m["coverage"][3, 3]) == 3
    assert np.nanmedian(m["mosaic"]) == pytest.approx(true, abs=0.05)   # no downward bias


def test_three_samples_reject_one_outlier(monkeypatch, tmp_path) -> None:
    wcs, shape = spherex_maps.target_grid(RA, DEC, 4.0)
    vals = [np.full(shape, 10.0), np.full(shape, 10.2), np.full(shape, 10.0)]
    vals[1][4, 4] = 900.0
    paths = _stack_frames(monkeypatch, tmp_path, vals, wcs, shape)
    band = [spherex_maps.Band("t", 4.2, 4.3)]
    m = spherex_maps.accumulate_bands(paths, band, wcs, shape, match_offsets=False)["t"]
    assert m["mosaic"][4, 4] == pytest.approx(10.0)
