"""Render PLUME option-4 determinant maps from their tab-separated scan index."""
import argparse
import csv
from dataclasses import dataclass
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import animation
import numpy as np


@dataclass
class Entry:
    index: int
    scan_value: float
    scan_value_2: float
    kperp: float
    kpar: float
    betap: float
    alphS_1: float
    normalization: str
    map_frequency_norm: str
    frequency_scale: float
    map: Path
    roots: Path


@dataclass
class Frame:
    entry: Entry
    norm: str
    x: np.ndarray
    y: np.ndarray
    z: np.ma.MaskedArray
    roots: np.ndarray


def read_index(path):
    entries = []
    seen = set()
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        missing = set(Entry.__annotations__) - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path}: missing columns {sorted(missing)}")
        for row in reader:
            try:
                e = Entry(**{key: cast(row[key]) for key, cast in Entry.__annotations__.items()})
            except (TypeError, ValueError) as exc:
                raise ValueError(f"{path}:{reader.line_num}: invalid scan entry: {exc}") from exc
            if e.index in seen or e.index < 0:
                raise ValueError(f"{path}: duplicate or negative index {e.index}")
            if e.normalization not in ("rho_ref", "d_ref") or e.map_frequency_norm not in (
                    "omega_ref", "kpar_va", "legacy"):
                raise ValueError(f"{path}: invalid normalization at index {e.index}")
            seen.add(e.index)
            e.map = path.parent / e.map
            e.roots = path.parent / e.roots
            entries.append(e)
    if not entries:
        raise ValueError(f"{path}: empty scan index")
    return entries


def read_grid(path):
    data = np.loadtxt(path, ndmin=2)
    if data.shape[1] != 5 or not np.isfinite(data[:, :2]).all():
        raise ValueError(f"{path}: expected five columns with finite coordinates")
    x, ix = np.unique(data[:, 0], return_inverse=True)
    y, iy = np.unique(data[:, 1], return_inverse=True)
    if np.unique(iy * len(x) + ix).size != len(data):
        raise ValueError(f"{path}: duplicate grid coordinates")
    if len(x)*len(y) != len(data) or min(len(x), len(y)) < 2:
        raise ValueError(f"{path}: missing grid coordinates or fewer than two nodes per axis")
    z = np.empty((len(y), len(x)))
    z[iy, ix] = np.where(np.isfinite(data[:, 2:]).all(axis=1), data[:, 2], np.nan)
    return x, y, np.ma.masked_invalid(z)


def load_frame(e, norm="auto", show_roots=True, positive=False):
    if norm == "auto":
        norm = "kpar_va" if e.map_frequency_norm == "kpar_va" else "omega_ref"
    # The recorded frequency_scale belongs to the original window, not the display.
    scale = 1.
    if norm == "kpar_va":
        with np.errstate(invalid="ignore", divide="ignore"):
            scale = e.kpar / np.sqrt(e.betap * e.alphS_1) if e.normalization == "rho_ref" else e.kpar
        if not np.isfinite(scale) or scale <= 0:
            raise ValueError(f"index {e.index}: kpar_va requires a finite positive frequency scale")
    x, y, z = read_grid(e.map)
    roots = np.empty((0, 2))
    if show_roots and e.roots.read_text().strip():
        roots = np.loadtxt(e.roots, usecols=(4, 5), ndmin=2)
        if positive:
            roots = roots[roots[:, 0] >= 0]
    return Frame(e, norm, x/scale, y/scale, z, roots/scale)


def color_limits(frames, args):
    values = np.concatenate([frame.z.compressed() for frame in frames])
    if values.size:
        low, high = np.percentile(values, args.percentiles)
    elif args.cmin is None or args.cmax is None:
        raise ValueError("no finite determinant samples for automatic color limits")
    if args.cmin is not None:
        low = args.cmin
    if args.cmax is not None:
        high = args.cmax
    if low == high and args.cmin is None and args.cmax is None:
        low, high = low - .5, high + .5
    if not np.isfinite([low, high]).all() or low >= high:
        raise ValueError("color limits must be finite with cmin < cmax")
    return low, high


def number(value):
    mantissa, sep, exponent = f"{value:.5g}".partition("e")
    if not sep:
        return mantissa
    factor = "" if mantissa == "1" else mantissa + r"\times "
    return factor + rf"10^{{{int(exponent)}}}"


def draw(fig, frame, args, title, bounds, colors):
    fig.clear()
    ax = fig.add_axes([.115, .13, .71, .69])
    bar = fig.add_axes([.855, .13, .024, .69])
    e = frame.entry
    levels = np.linspace(*colors, args.levels)
    if args.contour_only:
        plot = ax.contour(frame.x, frame.y, frame.z, levels=levels, cmap=args.cmap, linewidths=.85)
    else:
        plot = ax.contourf(frame.x, frame.y, frame.z, levels=levels, cmap=args.cmap, extend="both")
    cb = fig.colorbar(plot, cax=bar, ticks=np.linspace(*colors, 6), format="%.4g")
    cb.set_label(r"$\log_{10}|D|$", fontsize=13)
    ax.axhline(0, color="black", linestyle="--", linewidth=1, alpha=.8)
    ax.scatter(*frame.roots.T, s=42, facecolor="#e51b35", edgecolor="white", linewidth=1, zorder=4)
    unit = r"\Omega_{\rm ref}" if frame.norm == "omega_ref" else r"(k_\parallel v_{A,\rm ref})"
    ax.set(xlim=bounds[0], ylim=bounds[1])
    ax.set_xlabel(r"$\omega_r/" + unit + "$", fontsize=13)
    ax.set_ylabel(r"$\gamma/" + unit + "$", fontsize=13)
    ax.tick_params(direction="in", top=True, right=True)
    length = r"\rho_{\rm ref}" if e.normalization == "rho_ref" else r"d_{\rm ref}"
    info = (rf"$k_\parallel {length}={number(e.kpar)}$     $k_\perp {length}={number(e.kperp)}$     "
            rf"$\beta_{{\parallel,\rm ref}}={number(e.betap)}$     $A_{{\rm ref}}={number(e.alphS_1)}$")
    fig.text(.115, .935, title, fontsize=15, weight="bold")
    fig.text(.94, .935, f"Frame {e.index:06d}", ha="right", color="#455568")
    fig.text(.115, .865, info, fontsize=11)


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("index", type=Path, help="PLUME dispersion_*.index table")
    p.add_argument("--frequency-norm", choices=["auto", "omega_ref", "kpar_va"], default="auto",
                   help="display units (auto follows map construction, legacy uses omega_ref)")
    p.add_argument("--frame", type=int, help="one scan index (default first for static, all for movies)")
    p.add_argument("--start", type=int, help="first scan index, inclusive")
    p.add_argument("--stop", type=int, help="last scan index, inclusive")
    p.add_argument("--stride", type=int, default=1, help="take every Nth selected entry")
    p.add_argument("--color-scale", choices=["global", "local"], default="global", help="share or recompute limits")
    p.add_argument("--percentiles", type=float, nargs=2, default=(1, 99), help="lower and upper color percentiles")
    for key in ("cmin", "cmax"):
        p.add_argument("--"+key, type=float, help="override automatic "+key)
    for key in ("xlim", "ylim"):
        p.add_argument("--"+key, type=float, nargs=2, help="axis limits in display units")
    p.add_argument("--levels", type=int, default=35, help="number of contour levels")
    p.add_argument("--cmap", default="viridis", help="Matplotlib colormap")
    p.add_argument("--contour-only", action="store_true", help="draw contour lines without fill")
    p.add_argument("--no-roots", action="store_true", help="skip root files and markers")
    p.add_argument("--positive-roots", action="store_true", help="show only roots with nonnegative real frequency")
    p.add_argument("--format", choices=["png", "pdf"], default="png", help="static file type")
    p.add_argument("--movie", choices=["mp4", "gif"], help="write an animation instead of static figures")
    p.add_argument("--fps", type=int, default=5, help="frames per second")
    p.add_argument("--output-dir", type=Path, default=Path("figures/map_scan"), help="figure directory")
    p.add_argument("--dpi", type=int, default=150, help="raster resolution")
    a = p.parse_args(argv)
    if a.levels < 2 or min(a.stride, a.fps, a.dpi) < 1:
        p.error("levels must be at least 2 and stride, fps and dpi must be positive")
    if not 0 <= a.percentiles[0] < a.percentiles[1] <= 100:
        p.error("percentiles must increase between 0 and 100")
    for limits in (a.xlim, a.ylim):
        if limits and (not np.isfinite(limits).all() or limits[0] >= limits[1]):
            p.error("axis limits must be finite and increasing")
    if a.frame is not None and (a.start is not None or a.stop is not None or a.stride != 1):
        p.error("use --frame separately from range selection")
    return a


def select(entries, args):
    if args.frame is not None:
        return [e for e in entries if e.index == args.frame]
    if not args.movie and args.start is None and args.stop is None and args.stride == 1:
        return entries[:1]
    return [e for e in entries if (args.start is None or e.index >= args.start)
            and (args.stop is None or e.index <= args.stop)][::args.stride]


def main(argv=None):
    a = parse_args(argv)
    entries = select(read_index(a.index), a)
    if not entries:
        raise ValueError("no indexed frames match the selection")
    if a.movie:
        name, dependency = ("ffmpeg", "FFmpeg on PATH") if a.movie == "mp4" else ("pillow", "Pillow")
        if not animation.writers.is_available(name):
            raise RuntimeError(f"{a.movie} output requires {dependency}")
        writer = animation.writers[name](fps=a.fps)
    frames = [load_frame(e, a.frequency_norm, not a.no_roots, a.positive_roots) for e in entries]
    bounds = (a.xlim or (min(f.x[0] for f in frames), max(f.x[-1] for f in frames)),
              a.ylim or (min(f.y[0] for f in frames), max(f.y[-1] for f in frames)))
    shared = color_limits(frames, a) if a.color_scale == "global" else None
    run = a.index.stem.removeprefix("dispersion_").removeprefix("map_scan_").replace("_", " ")
    title = run[:1].upper() + run[1:] + " · Frequency map"
    a.output_dir.mkdir(parents=True, exist_ok=True)
    fig = plt.figure(figsize=(8, 6))
    def render(frame):
        draw(fig, frame, a, title, bounds, shared or color_limits([frame], a))
    try:
        if a.movie:
            path = a.output_dir / f"{a.index.stem}.{a.movie}"
            with writer.saving(fig, str(path), dpi=a.dpi):
                for frame in frames:
                    render(frame)
                    writer.grab_frame()
            print(path)
        else:
            for frame in frames:
                render(frame)
                path = a.output_dir / f"{a.index.stem}_{frame.entry.index:06d}.{a.format}"
                fig.savefig(path, dpi=a.dpi)
                print(path)
    finally:
        plt.close(fig)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, RuntimeError) as exc:
        raise SystemExit(f"plot_map_scan: {exc}") from exc
