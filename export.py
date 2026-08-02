"""
FITA export engine — SED plots, surface histograms, and MPEG-4 animation.

The SED plot shows the dual representation on a single figure:
  Left  y-axis  : physical energy flux [Jy] (log scale)
  Right y-axis  : display luminosity [0-1] (linear)
  Both plotted against wavelength [μm] on a log x-axis.
  Error bars, upper-limit arrows, and source type annotation are included.

MPEG-4 animation modes
-----------------------
  'wavelength'  : step through layers sorted by wavelength
  'opacity'     : animate layer opacity from 0 → 1 (reveals morphology changes)
  'flux_range'  : animate flux_min → flux_max slider (shows sensitivity to range)
  'composite'   : render the blended composite at each frame
  'time'        : animate layers that represent time steps

Each frame is rendered by FITACube.composite() with the appropriate state,
then written via matplotlib FuncAnimation → FFMpegWriter or Pillow GIF fallback.

Requirements:
  pip install matplotlib   (plots + animation)
  ffmpeg binary            (MPEG-4 output)
  pip install Pillow       (GIF fallback)
"""

from __future__ import annotations
import warnings
import tempfile
from pathlib import Path
from typing import List, Optional, Tuple, Union

import numpy as np

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.gridspec as gridspec
    from matplotlib.animation import FuncAnimation, FFMpegWriter, PillowWriter
    _MPL = True
except ImportError:
    _MPL = False


def _require_mpl():
    if not _MPL:
        raise ImportError("pip install matplotlib for FITA export")


# ── Dual SED plot ─────────────────────────────────────────────────────────────

def plot_dual_sed(
    sed,                         # DualSED instance from sed_analysis
    ax=None,
    title: str = "",
    show_histogram: bool = True,
    layers: Optional[list] = None,
    save_path: Optional[str] = None,
    figsize: Tuple = (12, 8),
    dpi: int = 150,
) -> "plt.Figure":
    """
    Plot the dual SED representation.

    Top panel   : physical flux [Jy] vs wavelength [μm]  — log/log
    Bottom panel: display luminosity [0-1] vs wavelength   — log/linear
                  + bolometric surface histogram (if show_histogram and layers)

    Upper limits shown as downward arrows.
    """
    _require_mpl()

    n_rows = 2 if not (show_histogram and layers) else 3
    fig = plt.figure(figsize=figsize, dpi=dpi)
    gs  = gridspec.GridSpec(n_rows, 2, figure=fig, hspace=0.35, wspace=0.35)

    wave_um = sed.wave_m * 1e6
    c_ms    = 2.997924e8
    freq_ghz = c_ms / np.clip(sed.wave_m, 1e-18, None) / 1e9

    # ── Panel 1: Physical flux SED ───────────────────────────────────────────
    ax1 = fig.add_subplot(gs[0, :])
    detections = ~sed.upper_limit
    if detections.any():
        ax1.errorbar(
            wave_um[detections], sed.flux_phys_jy[detections],
            yerr=sed.flux_err_jy[detections],
            fmt="o", color="steelblue", capsize=4, label="Detection",
            markersize=6, linewidth=1.5,
        )
        ax1.plot(wave_um[detections], sed.flux_phys_jy[detections],
                 "-", color="steelblue", alpha=0.5, linewidth=1)

    # upper limits
    ul_mask = sed.upper_limit & (sed.flux_phys_jy > 0)
    if ul_mask.any():
        ax1.quiver(
            wave_um[ul_mask], sed.flux_phys_jy[ul_mask] * 2,
            np.zeros(ul_mask.sum()), -sed.flux_phys_jy[ul_mask],
            scale=1, scale_units="y", color="firebrick", alpha=0.7,
            label="Upper limit",
        )

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlabel("Wavelength [μm]", fontsize=11)
    ax1.set_ylabel("Flux density [Jy]", fontsize=11)
    ax1.set_title(
        title or f"FITA Dual SED — pixel ({sed.px}, {sed.py}), "
                 f"type={sed.source_type}" +
                 (f", d={sed.distance_pc:.0f} pc" if sed.distance_pc else ""),
        fontsize=12,
    )
    ax1.legend(fontsize=9)
    ax1.grid(True, which="both", alpha=0.3)

    # instrument annotations
    for i, (w, f, inst) in enumerate(zip(wave_um, sed.flux_phys_jy, sed.instruments)):
        if np.isfinite(f) and f > 0:
            ax1.annotate(
                inst, (w, f), fontsize=6, rotation=45,
                textcoords="offset points", xytext=(4, 4), alpha=0.7,
            )

    # secondary x-axis in GHz
    ax1_top = ax1.twiny()
    ax1_top.set_xscale("log")
    ax1_top.set_xlim(ax1.get_xlim())
    # recalculate ticks in GHz for the current xlim
    wave_lim = np.array(ax1.get_xlim()) * 1e-6
    freq_lim = sorted(c_ms / wave_lim / 1e9)
    ax1_top.set_xlabel("Frequency [GHz]", fontsize=9, labelpad=2)

    # ── Panel 2: Display luminosity vs wavelength ─────────────────────────────
    ax2 = fig.add_subplot(gs[1, :])
    ax2.plot(wave_um, sed.lum_disp, "s-", color="darkorange",
             markersize=6, linewidth=1.5, label="Display luminosity")

    # overlay normalised physical flux for comparison
    fmax = np.nanmax(np.abs(sed.flux_phys_jy)) if len(sed.flux_phys_jy) > 0 else 1.0
    if fmax > 0:
        phys_norm = sed.flux_phys_jy / fmax
        ax2.plot(wave_um[detections], phys_norm[detections],
                 "^--", color="steelblue", alpha=0.5, markersize=5,
                 label="Phys. flux (normalised)")

    ax2.set_xscale("log")
    ax2.set_xlabel("Wavelength [μm]", fontsize=11)
    ax2.set_ylabel("Display luminosity [0-1]", fontsize=11)
    ax2.set_title("Dual Representation: Luminosity vs Normalised Energy Flux", fontsize=10)
    ax2.set_ylim(-0.05, 1.05)
    ax2.legend(fontsize=9)
    ax2.grid(True, which="both", alpha=0.3)
    ax2.fill_between(wave_um, sed.lum_disp, alpha=0.15, color="darkorange")

    # ── Panel 3: Bolometric surface histogram ─────────────────────────────────
    if show_histogram and layers and n_rows == 3:
        from .sed_analysis import bolometric_surface_histogram

        bw = np.array([l.wave_bwid or 1.0 for l in layers if l.visible])
        bc, hist = bolometric_surface_histogram(
            [l for l in layers if l.visible], n_bins=128,
            wavelength_weights=bw / bw.sum() if bw.sum() > 0 else None,
        )

        ax3l = fig.add_subplot(gs[2, 0])
        ax3l.bar(bc, hist, width=bc[1]-bc[0] if len(bc) > 1 else 0.01,
                 color="mediumseagreen", alpha=0.8, edgecolor="none")
        ax3l.set_xlabel("Display luminosity [0-1]", fontsize=10)
        ax3l.set_ylabel("Pixel count (bolometric weighted)", fontsize=9)
        ax3l.set_title("Bolometric Surface Luminosity Histogram", fontsize=10)
        ax3l.grid(axis="y", alpha=0.3)

        # per-layer physical flux range
        ax3r = fig.add_subplot(gs[2, 1])
        vis_layers = [l for l in layers if l.visible and l.wave_cval]
        if vis_layers:
            waves_um2 = [l.wave_cval * 1e6 for l in vis_layers]
            fmins = [l.flux_min or 0 for l in vis_layers]
            fmaxs = [l.flux_max or 1 for l in vis_layers]
            ax3r.fill_between(waves_um2, fmins, fmaxs, alpha=0.4,
                              color="mediumorchid", label="Flux range")
            ax3r.set_xscale("log")
            ax3r.set_yscale("log")
            ax3r.set_xlabel("Wavelength [μm]", fontsize=10)
            ax3r.set_ylabel("Flux range [Jy or raw units]", fontsize=9)
            ax3r.set_title("Layer Flux Ranges vs Wavelength", fontsize=10)
            ax3r.grid(True, alpha=0.3)

    fig.suptitle("FITA Bolometric SED — " + (title or "multi-wavelength stack"),
                 fontsize=13, y=1.01)

    if save_path:
        fig.savefig(save_path, bbox_inches="tight", dpi=dpi)
        print(f"SED plot saved: {save_path}")

    return fig


# ── MPEG-4 / GIF animation ────────────────────────────────────────────────────

def animate_stack(
    cube,                           # FITACube instance
    out_path: str,
    mode: str = "wavelength",       # 'wavelength'|'opacity'|'flux_range'|'composite'|'time'
    fps: int = 6,
    dpi: int = 120,
    figsize: Tuple = (8, 8),
    cmap: str = "inferno",
    colorbar: bool = True,
    annotation: bool = True,
    flux_range_steps: int = 30,
    stretch_mode: str = "asinh",
    ffmpeg_path: Optional[str] = None,
) -> None:
    """
    Export an animated MPEG-4 or GIF of the FITA cube.

    mode='wavelength' — each frame is one layer, sorted by wavelength.
                        Best for showing morphological changes across bands.
    mode='opacity'    — all layers visible; their opacity cycles 0→1→0.
    mode='flux_range' — re-renders with progressively tighter flux range,
                        showing how stretch/alpha respond to range changes.
    mode='composite'  — each frame is the full composite with one layer
                        highlighted at a time.
    mode='time'       — layers treated as time steps (chronological).

    Output format: .mp4 if ffmpeg is available, else .gif via Pillow.
    """
    _require_mpl()

    out_path = Path(out_path)
    use_mp4  = out_path.suffix.lower() == ".mp4"

    # verify ffmpeg
    if use_mp4:
        import shutil
        if ffmpeg_path:
            matplotlib.rcParams["animation.ffmpeg_path"] = ffmpeg_path
        elif shutil.which("ffmpeg") is None:
            warnings.warn(
                "ffmpeg not found — falling back to GIF output. "
                "Install ffmpeg: https://ffmpeg.org/download.html",
                stacklevel=2,
            )
            use_mp4  = False
            out_path = out_path.with_suffix(".gif")

    layers = cube.layers if hasattr(cube, "layers") else cube
    visible = [l for l in layers if l.visible]
    if not visible:
        raise ValueError("No visible layers to animate")

    # sort by wavelength for wavelength/time modes
    if mode in ("wavelength", "time"):
        visible = sorted(visible, key=lambda l: l.wave_cval or l.layer_id)

    # ── Frame generator ──────────────────────────────────────────────────────
    fig, ax = plt.subplots(figsize=figsize, dpi=dpi)
    ax.set_axis_off()

    def _flux_display(layer):
        fmin = layer.flux_min if layer.flux_min is not None else float(np.nanmin(layer.flux_data))
        fmax = layer.flux_max if layer.flux_max is not None else float(np.nanmax(layer.flux_data))
        from fita.flux import normalise, stretch as fstretch
        normed = normalise(layer.flux_data, fmin, fmax)
        return fstretch(normed, mode=stretch_mode)

    if mode == "wavelength" or mode == "time":
        frames_data = [_flux_display(l) for l in visible]
        frame_labels = []
        for l in visible:
            if l.wave_cval:
                frame_labels.append(
                    f"{l.name}  λ={l.wave_cval*1e9:.0f} nm" if l.wave_cval < 1e-6
                    else f"{l.name}  λ={l.wave_cval*1e6:.1f} μm"
                )
            else:
                frame_labels.append(l.name)

    elif mode == "flux_range":
        base_layer = visible[0]
        finite = base_layer.flux_data[np.isfinite(base_layer.flux_data)]
        fmin_g = float(np.percentile(finite, 0.1))
        fmax_g = float(np.percentile(finite, 99.9))
        fmid   = float(np.median(finite))
        steps  = flux_range_steps
        mins   = np.linspace(fmin_g, fmid, steps)
        maxs   = np.linspace(fmax_g, fmid * 1.5, steps)
        frames_data  = []
        frame_labels = []
        from fita.flux import normalise, stretch as fstretch
        for flo, fhi in zip(mins, maxs):
            normed = normalise(base_layer.flux_data, flo, fhi)
            frames_data.append(fstretch(normed, mode=stretch_mode))
            frame_labels.append(f"flux [{flo:.2g}, {fhi:.2g}]")

    elif mode == "opacity":
        n_steps = 20
        t = np.concatenate([np.linspace(0, 1, n_steps), np.linspace(1, 0, n_steps)])
        frames_data  = list(t)
        frame_labels = [f"opacity {o:.2f}" for o in t]
        base_composite = cube.composite() if hasattr(cube, "composite") else \
                         _flux_display(visible[0])

    elif mode == "composite":
        frames_data  = visible
        frame_labels = [l.name for l in visible]

    n_frames = len(frames_data)
    im = ax.imshow(
        frames_data[0] if not (mode == "opacity") else base_composite,
        cmap=cmap, origin="lower", vmin=0, vmax=1, interpolation="nearest",
    )

    if colorbar:
        cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
        cbar.set_label("Display luminosity" if mode != "flux_range" else "Normalised flux",
                       fontsize=9)

    title_obj = ax.set_title(frame_labels[0], fontsize=11)

    def _update(frame_idx):
        if mode == "opacity":
            opacity_val = frames_data[frame_idx]
            for l in visible:
                l.opacity = float(opacity_val)
            data = cube.composite() if hasattr(cube, "composite") else base_composite
        elif mode == "composite":
            layer = frames_data[frame_idx]
            data  = _flux_display(layer)
        else:
            data = frames_data[frame_idx]

        im.set_array(data)
        title_obj.set_text(frame_labels[frame_idx])
        return im, title_obj

    anim = FuncAnimation(
        fig, _update, frames=n_frames,
        interval=int(1000 / fps), blit=True,
    )

    if use_mp4:
        writer = FFMpegWriter(fps=fps, metadata={"title": "FITA Stack Animation"},
                              codec="libx264", bitrate=2500,
                              extra_args=["-pix_fmt", "yuv420p"])
        anim.save(str(out_path), writer=writer)
    else:
        writer_gif = PillowWriter(fps=fps)
        anim.save(str(out_path), writer=writer_gif)

    plt.close(fig)
    print(f"Animation saved: {out_path}  ({n_frames} frames @ {fps} fps)")


# ── Quick single-layer plot ───────────────────────────────────────────────────

def plot_layer(
    layer,
    cmap: str = "inferno",
    stretch_mode: str = "asinh",
    show_alpha: bool = True,
    save_path: Optional[str] = None,
    dpi: int = 150,
) -> "plt.Figure":
    """
    Plot a single FITALayer with its alpha channel side-by-side.
    """
    _require_mpl()
    from fita.flux import normalise, stretch as fstretch

    fmin = layer.flux_min if layer.flux_min is not None else float(np.nanmin(layer.flux_data))
    fmax = layer.flux_max if layer.flux_max is not None else float(np.nanmax(layer.flux_data))
    display = fstretch(normalise(layer.flux_data, fmin, fmax), mode=stretch_mode)

    ncols = 2 if show_alpha and layer.alpha_data is not None else 1
    fig, axes = plt.subplots(1, ncols, figsize=(6 * ncols, 5), dpi=dpi)
    if ncols == 1:
        axes = [axes]

    im0 = axes[0].imshow(display, cmap=cmap, origin="lower", vmin=0, vmax=1)
    axes[0].set_title(f"Flux display ({stretch_mode})\n{layer.name}", fontsize=10)
    fig.colorbar(im0, ax=axes[0], fraction=0.046)

    if ncols == 2:
        im1 = axes[1].imshow(layer.alpha_float, cmap="gray", origin="lower", vmin=0, vmax=1)
        axes[1].set_title(f"Alpha channel ({layer.alpha_src})\n{layer.name}", fontsize=10)
        fig.colorbar(im1, ax=axes[1], fraction=0.046)

    wave_label = ""
    if layer.wave_cval:
        lam = layer.wave_cval
        wave_label = (f"λ={lam*1e9:.0f} nm" if lam < 1e-6 else f"λ={lam*1e6:.2f} μm")
    fig.suptitle(f"FITA Layer {layer.layer_id}  {wave_label}", fontsize=12)

    if save_path:
        fig.savefig(save_path, bbox_inches="tight", dpi=dpi)
    return fig
