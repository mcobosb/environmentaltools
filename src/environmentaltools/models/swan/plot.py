"""Figures of a SWAN project: grids, boundaries and output points; result maps."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .cases import boundary_distances
from .read import read_map

#: Colour bar labels of the map columns (others are shown with their column name).
QUANTITY_LABELS = {
    "hs": "Hs (m)", "hswell": "Hs swell (m)", "tps": "Tp (s)", "rtp": "Tp (s)", "tm01": "Tm01 (s)", "tm02": "Tm02 (s)",
    "tmm10": "Tm-1,0 (s)", "per": "T (s)", "rper": "T (s)", "dir": "Mean direction (°, nautical)",
    "pdir": "Peak direction (°, nautical)", "dspr": "Directional spreading (°)", "depth": "Depth (m)",
    "wlength": "Wave length (m)", "steepw": "Wave steepness (-)", "qb": "Fraction of breaking waves (-)",
    "setup": "Set-up (m)", "ubot": "Ubot (m/s)", "urms": "Urms (m/s)", "dissip": "Dissipation (W/m²)",
}


def plot_grids(cfg, ax=None, every=10, depth=True):
    """Grids (outline and every ``every``-th grid line), forced boundaries and output points.

    Every kind of boundary is drawn: ``side`` (the side SWAN forces, :meth:`Grid.compass_side`), ``segment_ij`` and
    ``segment_xy``.

    Args:
        cfg (SwanConfig): Configuration.
        every (int): Draw one grid line every ``every`` nodes.
        depth (bool): Shade the depth of the first (outer) grid.
    """
    grids = cfg.grids()
    if ax is None:
        first = grids[cfg.grid_names[0]]
        w, h = np.nanmax(first.x) - np.nanmin(first.x), np.nanmax(first.y) - np.nanmin(first.y)
        _, ax = plt.subplots(figsize=(11, min(14, max(4, 11 * h / w + 2.5))))
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    for k, name in enumerate(cfg.grid_names):
        g, c = grids[name], colors[k % len(colors)]
        if depth and k == 0 and g.depth is not None:
            pc = ax.pcolormesh(g.x, g.y, np.where(g.depth > cfg["set"]["depmin"], g.depth, np.nan),
                               cmap="Blues", shading="auto")
            plt.colorbar(pc, ax=ax, label=f"depth of '{name}' (m)", orientation="horizontal", fraction=0.04,
                         pad=0.1)
        for jj in range(0, g.shape[0], every):
            ax.plot(g.x[jj], g.y[jj], color=c, lw=0.3, alpha=0.6)
        for ii in range(0, g.shape[1], every):
            ax.plot(g.x[:, ii], g.y[:, ii], color=c, lw=0.3, alpha=0.6)
        j, i = g.perimeter()
        ax.plot(np.r_[g.x[j, i], g.x[0, 0]], np.r_[g.y[j, i], g.y[0, 0]], color=c, lw=1.2, label=name)
        for b, spec in enumerate(cfg["grids"][name].get("boundaries") or []):
            if "side" in spec:
                jj, ii = g.sides()[g.compass_side(str(spec["side"]), cfg["set"]["nor"])]
                bx, by = g.x[jj, ii], g.y[jj, ii]
            elif "segment_ij" in spec:
                d = boundary_distances(cfg, name, b)
                bx, by = d.x, d.y
            elif "segment_xy" in spec:
                bx, by = np.asarray(spec["segment_xy"], dtype=float).T
            else:
                continue
            _side_line(ax, bx, by, "red", 3.5,
                       label="forced boundary" if not ax.get_legend_handles_labels()[1].count("forced boundary") else None)
    pts = cfg["outputs"].get("points")
    if pts is not None:
        p = pd.read_csv(cfg.path(pts)) if isinstance(pts, str) else pd.DataFrame(pts)
        ax.plot(p.x, p.y, "k^", ms=5)
        for r in p.itertuples():
            ax.annotate(getattr(r, "name", ""), (r.x, r.y), fontsize=7, xytext=(3, 3), textcoords="offset points")
    _grid_margin(ax)
    ax.set_aspect("equal")
    _km_axes(ax)
    ax.legend(fontsize=8)
    ax.set_title("Grids, forced boundaries and output points", fontsize=10)
    ax.figure.tight_layout()
    return ax


def plot_states(states, file_name=None, labels=12):
    """Sea states as SWAN will read them, to check the table before running (``cases/states.png`` of ``prepare``).

    Three panels: Hs against Tp, the wave directions (rose, radius Hs) and the wind (rose, radius the speed).
    Directions are nautical (coming from, clockwise from North), as the workflow writes them: a table in another
    convention, or with columns swapped, shows up here.

    Args:
        states (pd.DataFrame): Output of :func:`load_states` (``Hs``, ``Tp``, ``Dir`` and optionally ``Vv``,
            ``DirV``).
        file_name (str | Path | None): Save the figure here.
        labels (int): Write the id of every state when there are at most this many.

    Returns:
        matplotlib.figure.Figure: The figure.
    """
    colour = plt.rcParams["axes.prop_cycle"].by_key()["color"][0]
    named = len(states) <= labels
    fig = plt.figure(figsize=(14, 4.6))
    ax = fig.add_subplot(1, 3, 1)
    ax.scatter(states["Tp"], states["Hs"], s=36, color=colour, edgecolor="white", linewidth=0.8, zorder=3)
    ax.set_xlabel("Tp (s)")
    ax.set_ylabel("Hs (m)")
    ax.set_title(f"Sea states ({len(states)})")
    ax.grid(color="0.9", lw=0.6)
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)
    if named:
        for sid, r in states.iterrows():
            ax.annotate(sid, (r["Tp"], r["Hs"]), xytext=(4, 4), textcoords="offset points", fontsize=8, color="0.3")
    has_wind = "Vv" in states and "DirV" in states and states["Vv"].notna().any()
    for k, (d, r, title) in enumerate([("Dir", "Hs", "Waves: direction (from), Hs (m)"),
                                       ("DirV", "Vv", "Wind: direction (from), speed (m/s)")], 2):
        ax = fig.add_subplot(1, 3, k, projection="polar")
        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)                                  # nautical: clockwise from North
        ax.set_title(title, pad=22)
        ax.grid(color="0.85", lw=0.6)
        if d == "DirV" and not has_wind:
            ax.set_yticklabels([])
            ax.text(0.5, 0.5, "no wind", transform=ax.transAxes, ha="center", va="center", color="0.4")
            continue
        theta = np.radians(states[d].to_numpy(dtype=float))
        ax.scatter(theta, states[r], s=36, color=colour, edgecolor="white", linewidth=0.8, zorder=3)
        ax.set_rmax(1.15 * np.nanmax(states[r].to_numpy(dtype=float)))
        ax.set_rlabel_position(67.5)
        ax.tick_params(axis="y", labelsize=8, labelcolor="0.4")
        if named:
            for sid, row in states.iterrows():
                ax.annotate(sid, (np.radians(row[d]), row[r]), xytext=(4, 4), textcoords="offset points",
                            fontsize=8, color="0.3")
    fig.tight_layout(w_pad=3)
    if file_name is not None:
        fig.savefig(file_name, dpi=130, bbox_inches="tight")
    return fig


def _map_shape(cfg, grid):
    """Node shape ``(ny, nx)`` of the map of ``grid`` (whole grid or subgrid)."""
    sub = ((cfg["outputs"].get("maps") or {}).get(grid) or {}).get("subgrid")
    if sub:
        i1, i2, j1, j2 = sub
        return j2 - j1 + 1, i2 - i1 + 1
    return cfg.grids()[grid].shape


def _side_line(ax, x, y, color, lw, **kw):
    """Draw a stretch along a grid side on top of the depth and the grid lines, with a white edge."""
    from matplotlib import patheffects

    return ax.plot(x, y, color=color, lw=lw, solid_capstyle="butt", zorder=5,
                   path_effects=[patheffects.Stroke(linewidth=lw + 2.5, foreground="white"), patheffects.Normal()],
                   **kw)


def _grid_margin(ax, margin=0.03):
    """Leave room around the grids, so that a line along their sides is not hidden under the frame of the axes."""
    ax.use_sticky_edges = False                              # pcolormesh would keep the limits at its edges
    ax.margins(margin)


def _km_axes(ax):
    from matplotlib.ticker import FuncFormatter

    f = FuncFormatter(lambda v, _: f"{v / 1000:g}")          # 13.5 km stays 13.5 (not 14, repeated)
    ax.xaxis.set_major_formatter(f)
    ax.yaxis.set_major_formatter(f)
    ax.set_xlabel("x (km)", fontsize=8)
    ax.set_ylabel("y (km)", fontsize=8)
    ax.tick_params(labelsize=7)


def plot_map(cfg, case, grid, quantity="hs", ax=None, cmap="viridis", arrows="dir", n_arrows=20, folder=None,
             levels=20, minus=None, **kw):
    """Map of a result quantity for a case (from ``map_<grid>.tab``), with direction arrows.

    The values are drawn on the structured (curvilinear or regular) grid, with the node
    coordinates of the grid (the XP/YP of a SWAN table keep only ~4 significant digits:
    ±50 m in x and ±500 m in y in UTM), so dry nodes and land stay blank.

    Args:
        n_arrows (int): Approximate number of arrows along each axis (one per spatial bin).
        minus (str | None): Another case: the map is then ``case − minus`` (the same grid), without arrows.
    """
    m = read_map(cfg, case, grid, folder)
    if minus is not None:
        m[quantity] = m[quantity] - read_map(cfg, minus, grid)[quantity].to_numpy()
        arrows = None
    if ax is None:
        _, ax = plt.subplots(figsize=(8, 7))
    wet = m[quantity].notna()
    shape = _map_shape(cfg, grid)
    structured = len(m) == shape[0] * shape[1]
    if structured:
        g = cfg.grids()[grid]
        sel = (slice(None), slice(None))
        sub = ((cfg["outputs"].get("maps") or {}).get(grid) or {}).get("subgrid")
        if sub:
            i1, i2, j1, j2 = sub
            sel = (slice(j1, j2 + 1), slice(i1, i2 + 1))
        # node coordinates from the grid, not XP/YP (~4 significant digits); missing nodes keep XP/YP
        gx, gy = g.x[sel].ravel(), g.y[sel].ravel()
        missing = np.isnan(gx) | np.isnan(gy)
        m = m.assign(x=np.where(missing, m.get("x", np.nan), gx), y=np.where(missing, m.get("y", np.nan), gy))
        # land = nodes dry in the INPUT bathymetry (output DEPTH includes the wave set-up, so land
        # nodes stored at DEPMIN can appear slightly wet with Hs ≈ 0)
        dep = g.depth[sel]
        wet &= pd.Series((np.nan_to_num(dep, nan=0).ravel() > cfg["set"]["depmin"]) & ~missing, index=m.index)
    elif "depth" in m:
        wet &= m.depth > cfg["set"]["depmin"]
    if structured:
        X, Y = m.x.to_numpy().reshape(shape), m.y.to_numpy().reshape(shape)
        Z = np.ma.masked_where(~wet.to_numpy().reshape(shape), m[quantity].to_numpy().reshape(shape))
        tc = ax.contourf(X, Y, Z, levels=levels, cmap=cmap, **kw)
    else:                                                      # unknown layout: scattered nodes
        tc = ax.tricontourf(m.x[wet], m.y[wet], m[quantity][wet], levels=levels, cmap=cmap, **kw)
    label = QUANTITY_LABELS.get(quantity, quantity)
    plt.colorbar(tc, ax=ax, label=f"Δ {label}" if minus is not None else label, shrink=0.8)
    if arrows and arrows in m:
        s = m[wet & m[arrows].notna()]
        bx = np.floor((s.x - s.x.min()) / (np.ptp(s.x) / n_arrows + 1e-9))
        by = np.floor((s.y - s.y.min()) / (np.ptp(s.y) / n_arrows + 1e-9))
        s = s.groupby([bx, by]).first()
        a = np.deg2rad(270 - s[arrows])          # nautical (from) → cartesian (towards)
        ax.quiver(s.x, s.y, np.cos(a), np.sin(a), color="k", width=0.0025, headwidth=4,
                  scale=1.6 * n_arrows, pivot="middle")
    ax.set_xlim(m.x[wet].min(), m.x[wet].max())
    ax.set_ylim(m.y[wet].min(), m.y[wet].max())
    ax.set_aspect("equal")
    _km_axes(ax)
    return ax


def plot_wave_field(cfg, case, grid, quantity="hs", folder=None, depth_min=1.0, **kw):
    """Publication map of a case: same figure as :func:`environmentaltools.models.delft3d.plot_wave_field`.

    Reads ``map_<grid>.tab`` (see :func:`read_map`) and draws it with
    :func:`environmentaltools.models.delft3d.plot_wave_field_grid` (cartopy UTM
    basemap, coastline, land fill, arrows scaled by the field), so Delft3D and
    SWAN figures look the same. Land and dry nodes are taken from the INPUT
    bathymetry; nodes shallower than ``depth_min`` are hidden, as in Delft3D.

    Args:
        cfg (SwanConfig): Configuration.
        case (str): Case name.
        grid (str): Grid name (its map must be a whole grid, not a subgrid).
        quantity (str): Column of the map to draw (``hs``, ``tps``…).
        folder (str | Path | None): Folder with ``map_<grid>.tab`` (else
            ``results_dir/<case>`` or ``archive_dir/<case>``).
        depth_min (float): Hide nodes shallower than this (m). 0/None = only dry nodes.
        **kw: Passed to ``plot_wave_field_grid`` (``coast_xyz``, ``cmap``, ``vmin``,
            ``vmax``, ``quiver_stride``, ``quiver_scale``, ``quiver_color``, ``title``,
            ``fname``…). Arrows use the map column ``dir`` when present
            (``directions=None`` to switch them off).

    Returns:
        matplotlib.axes.GeoAxes: The cartopy axes.
    """
    from ..delft3d.plot import plot_wave_field_grid

    m = read_map(cfg, case, grid, folder)
    shape = _map_shape(cfg, grid)
    if len(m) != shape[0] * shape[1] or ((cfg["outputs"].get("maps") or {}).get(grid) or {}).get("subgrid"):
        raise ValueError(f"map_{grid}.tab of {case} is not a whole-grid map {shape}")
    g = cfg.grids()[grid]
    dep = np.nan_to_num(g.depth, nan=0.0)
    hide = ~(dep > max(depth_min or 0.0, cfg["set"]["depmin"]))
    # node coordinates from the grid: XP/YP of a TABLE keep only ~4 significant digits
    # (0.5383E+06 → ±50 m in x, ±500 m in y in UTM), which turns the grid edges into steps
    X, Y = g.x, g.y
    val = np.where(hide, np.nan, m[quantity].to_numpy().reshape(shape))
    if "directions" not in kw and "dir" in m:
        kw["directions"] = m["dir"].to_numpy().reshape(shape)     # nautical (SET NAUTICAL)
    variable = {"hs": "hsign"}.get(quantity, quantity)
    kw.setdefault("title", "")
    return plot_wave_field_grid(X, Y, val, variable=variable, **kw)


def plot_case_maps(cfg, case, folder=None, quantity=None, file_name=None, dpi=None):
    """One panel per saved map of a case (all grids), with the output points; optionally saved to a PNG.

    Defaults come from ``outputs: figures:`` (``quantity``, ``dpi``, ``n_arrows``).
    """
    import json
    from pathlib import Path

    fs = cfg["outputs"].get("figures") or {}
    quantity = quantity or fs.get("quantity", "hs")
    grids = [g for g in cfg.grid_names if (cfg["outputs"].get("maps") or {}).get(g)]
    fig, axs = plt.subplots(1, len(grids), figsize=(7 * len(grids), 5.5), squeeze=False)
    pts = None
    if (cfg.cases_dir / "_common" / "points.csv").exists():
        pts = pd.read_csv(cfg.cases_dir / "_common" / "points.csv")
    metas = [Path(folder) / "case.json"] if folder else []
    metas += [cfg.results_dir / case / "case.json", cfg.cases_dir / case / "case.json"]
    meta_f = next((f for f in metas if f.exists()), None)
    v = json.loads(meta_f.read_text())["values"] if meta_f else {}
    vmax = max(np.nanmax(read_map(cfg, case, g, folder)[quantity].to_numpy()) for g in grids)
    from matplotlib.ticker import MaxNLocator

    levels = MaxNLocator(nbins=20).tick_values(0, vmax if vmax > 0 else 1)    # round values, same in every panel
    for ax, g in zip(axs[0], grids):
        plot_map(cfg, case, g, quantity, ax=ax, folder=folder, n_arrows=fs.get("n_arrows", 20), levels=levels)
        if pts is not None:
            xl, yl = ax.get_xlim(), ax.get_ylim()
            p = pts[pts.x.between(*xl) & pts.y.between(*yl)]
            ax.plot(p.x, p.y, "w^", ms=6, mec="k")
            for r in p.itertuples():
                ax.annotate(r.name, (r.x, r.y), fontsize=7, xytext=(3, 3), textcoords="offset points")
        ax.set_title(f"{case} – {g}", fontsize=9)
    if v:
        fig.suptitle(f"Hs {v.get('Hs', np.nan):.2f} m, Tp {v.get('Tp', np.nan):.1f} s, Dir {v.get('Dir', np.nan):.0f}°"
                     + (f", wind {v['Vv']:.1f} m/s {v['DirV']:.0f}°" if v.get("Vv") is not None else ""), fontsize=10)
    fig.tight_layout()
    if file_name:
        fig.savefig(file_name, dpi=dpi or fs.get("dpi", 120))
        plt.close(fig)
    return fig


def plot_compare(cases, a, b, file_name=None):
    """Variant ``a`` against the reference ``b``: one panel per compared quantity, a marker per sea state and point,
    and the 1:1 line (output of :func:`~environmentaltools.models.swan.compare_variants`).

    Returns:
        matplotlib.figure.Figure: The figure.
    """
    qs = [c[:-5] for c in cases.columns if c.endswith("_diff")]
    colour = plt.rcParams["axes.prop_cycle"].by_key()["color"][0]
    fig, axs = plt.subplots(1, len(qs), figsize=(4.6 * len(qs), 4.6), squeeze=False)
    for ax, q in zip(axs[0], qs):
        x, y = cases[f"{q}_{b}"], cases[f"{q}_{a}"]
        if q in ("dir", "pdir"):                                   # directions: the range of the data
            lo, hi = max(0.0, min(x.min(), y.min()) - 10), min(360.0, max(x.max(), y.max()) + 10)
        else:
            lo, hi = min(0.0, x.min(), y.min()), max(x.max(), y.max()) * 1.05
        ax.plot([lo, hi], [lo, hi], color="0.6", lw=1, zorder=1)
        ax.scatter(x, y, s=24, color=colour, edgecolor="white", linewidth=0.6, zorder=3)
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_aspect("equal")
        label = QUANTITY_LABELS.get(q, q)
        ax.set_xlabel(f"{label}, {b}")
        ax.set_ylabel(f"{label}, {a}")
        d = cases[f"{q}_diff"]
        ax.set_title(f"{q}: largest |{a} − {b}| {d.abs().max():.3g}", fontsize=10)
        ax.grid(color="0.9", lw=0.6)
    fig.suptitle(f"{a} against {b} ({len(cases)} sea states × points)", fontsize=11)
    fig.tight_layout()
    if file_name is not None:
        fig.savefig(file_name, dpi=130, bbox_inches="tight")
    return fig


def plot_compare_maps(cfg, case_a, case_b, quantity="hs", file_name=None):
    """Maps of the difference ``case_a − case_b`` (two cases of the same state), one panel per saved map, with a
    diverging colour scale centred on 0 and the output points.

    Returns:
        matplotlib.figure.Figure: The figure.
    """
    from matplotlib.ticker import MaxNLocator

    grids = [g for g in cfg.grid_names if (cfg["outputs"].get("maps") or {}).get(g)]
    fig, axs = plt.subplots(1, len(grids), figsize=(7 * len(grids), 5.5), squeeze=False)
    dmax = max(np.nanmax(np.abs(read_map(cfg, case_a, g)[quantity].to_numpy()
                                - read_map(cfg, case_b, g)[quantity].to_numpy())) for g in grids)
    dmax = dmax if dmax > 0 else 1.0
    levels = MaxNLocator(nbins=20, symmetric=True).tick_values(-dmax, dmax)
    pts = None
    if (cfg.cases_dir / "_common" / "points.csv").exists():
        pts = pd.read_csv(cfg.cases_dir / "_common" / "points.csv")
    for ax, g in zip(axs[0], grids):
        plot_map(cfg, case_a, g, quantity, ax=ax, minus=case_b, cmap="RdBu_r", levels=levels, extend="both")
        if pts is not None:
            xl, yl = ax.get_xlim(), ax.get_ylim()
            p = pts[pts.x.between(*xl) & pts.y.between(*yl)]
            ax.plot(p.x, p.y, "k^", ms=5, mfc="white")
        ax.set_title(f"{case_a} − {case_b} – {g}", fontsize=9)
    fig.tight_layout()
    if file_name:
        fig.savefig(file_name, dpi=120)
    return fig


def _nested_in(grids):
    """``{grid: parent}`` of the nested grids of a project file or configuration (``{}`` for plain grids)."""
    if hasattr(grids, "grids") and hasattr(grids, "grid_names"):          # SwanConfig
        spec = grids["grids"]
    elif isinstance(grids, (str, Path)) and Path(grids).suffix.lower() in (".yaml", ".yml"):
        import yaml

        spec = (yaml.safe_load(Path(grids).read_text(encoding="utf-8")) or {}).get("grids") or {}
    else:
        return {}
    return {n: g["nested_in"] for n, g in spec.items() if isinstance(g, dict) and g.get("nested_in")}


def _as_grids(grids):
    """``{name: Grid | (grd, dep) | {"grd", "dep"}}``, a list of those or a :class:`SwanConfig` → ``{name: Grid}``."""
    from ..common.grids import Grid

    if hasattr(grids, "grids") and hasattr(grids, "grid_names"):          # SwanConfig
        return grids.grids()
    if isinstance(grids, (str, Path)) and Path(grids).suffix.lower() in (".yaml", ".yml"):
        # project file still without boundaries: read its grids without validating it
        import yaml

        from .config import DEFAULTS, SwanConfig, deep_merge

        cfg = SwanConfig.__new__(SwanConfig)
        cfg.file = Path(grids).resolve()
        cfg.base_dir = cfg.file.parent
        cfg.data = deep_merge(DEFAULTS, yaml.safe_load(cfg.file.read_text(encoding="utf-8")) or {})
        cfg._grids = None
        return {name: cfg.load_grid(name) for name in cfg.data["grids"]}
    if not isinstance(grids, dict):
        grids = {f"grid{k + 1}": g for k, g in enumerate(grids)}
    out = {}
    for name, g in grids.items():
        if isinstance(g, Grid):
            out[name] = g
        elif isinstance(g, dict):
            out[name] = Grid.from_delft(g["grd"], g.get("dep"), name)
        else:
            out[name] = Grid.from_delft(g[0], g[1] if len(g) > 1 else None, name)
    return out


def inspect_grids(grids, points=None, depmin=0.05, file_name=None, table_file=None, verbose=True):
    """Grids before writing the project file: which sides are open sea, to choose the boundaries.

    Draws every grid (depth of the first one, outline of the others) with each stretch of water
    along its sides as a thick line coloured by its mean depth and labelled with its side and its
    ``segment_ij``, plus the output points; and lists those stretches
    (:meth:`~environmentaltools.models.common.Grid.boundary_stretches`). The open-sea boundary is
    usually the longest, deepest stretch; short or shallow ones are coast, harbours or river mouths.

    Args:
        grids (str | Path | dict | list | SwanConfig): The project file (its ``grids`` section is enough:
            ``boundaries`` can still be missing), ``{name: (grd, dep)}`` (Delft3D/RGFGRID files),
            ``{name: Grid}`` or a loaded configuration.
        points (str | Path | pd.DataFrame | None): Points (columns ``name``, ``x``, ``y``) drawn on top.
        depmin (float): Minimum depth of a wet node (m).
        file_name (str | Path | None): Save the figure here.
        table_file (str | Path | None): Save the table of stretches here (Excel).
        verbose (bool): Print which grids were read and from which files.

    Returns:
        pd.DataFrame: Stretches of water along the sides of every grid.
    """
    from matplotlib.colors import Normalize

    gs = _as_grids(grids)
    nested = _nested_in(grids)
    if verbose:
        where = f" from {grids}" if isinstance(grids, (str, Path)) else ""
        print(f"{len(gs)} grid(s){where}:")
        for name, g in gs.items():
            src = g.source or {}
            files = " + ".join(Path(f).name for f in (src.get("grd"), src.get("dep")) if f) or g.kind
            folder = f"  ({Path(src['grd']).parent})" if src.get("grd") else ""
            note = f"; nested in '{nested[name]}', which forces it: no boundaries" if name in nested else ""
            print(f"  {name}: {files}, {g.shape[1]} × {g.shape[0]} nodes (i × j){folder}{note}")
    for g in gs.values():
        if g.bathymetry_warning():
            print(g.bathymetry_warning())
    table = pd.concat([g.boundary_stretches(depmin) for n, g in gs.items() if n not in nested], ignore_index=True)
    first = next(iter(gs.values()))
    w, h = np.nanmax(first.x) - np.nanmin(first.x), np.nanmax(first.y) - np.nanmin(first.y)
    fig, ax = plt.subplots(figsize=(11, min(14, max(6, 11 * h / w + 3))))
    pc = ax.pcolormesh(first.x, first.y, np.where(first.depth > depmin, first.depth, np.nan), cmap="Blues",
                       shading="auto")
    fig.colorbar(pc, ax=ax, label=f"depth of '{first.name}' (m)", orientation="horizontal", fraction=0.04, pad=0.08)
    norm = Normalize(0, max(1.0, float(table["depth_max"].max())) if len(table) else 1.0)
    cmap = plt.get_cmap("autumn_r")                         # deep stretches red, as the forced boundaries later
    for k, (name, g) in enumerate(gs.items()):
        j, i = g.perimeter()
        ax.plot(np.r_[g.x[j, i], g.x[0, 0]], np.r_[g.y[j, i], g.y[0, 0]], color="0.35", lw=0.8)
        for r in table[table["grid"] == name].itertuples():
            i1, j1, i2, j2 = r.segment_ij                   # sides run in increasing index order
            jj, ii = g.sides()[r.side]
            sel = slice(j1, j2 + 1) if r.side.startswith("i") else slice(i1, i2 + 1)
            jj, ii = jj[sel], ii[sel]
            _side_line(ax, g.x[jj, ii], g.y[jj, ii], cmap(norm(r.depth_mean)), 4)
            m = len(jj) // 2
            xm, ym = g.x[jj[m], ii[m]], g.y[jj[m], ii[m]]
            u = np.array([np.nanmean(g.x) - xm, np.nanmean(g.y) - ym])      # label towards the inside of the grid
            u = 45 * u / (np.hypot(*u) or 1)
            ax.annotate(f"{name} · {r.side}\n{r.segment_ij}\n{r.depth_min:g}–{r.depth_max:g} m · {r.nodes} nodes",
                        (xm, ym), fontsize=7, xytext=tuple(u), textcoords="offset points",
                        ha="left" if u[0] >= 0 else "right", va="bottom" if u[1] >= 0 else "top",
                        arrowprops=dict(arrowstyle="-", color="0.4", lw=0.6),
                        bbox=dict(facecolor="white", edgecolor="0.6", alpha=0.85, pad=1.5))
        ax.annotate(f"{name} (0, 0)", (g.x[0, 0], g.y[0, 0]), fontsize=7, color="0.3", xytext=(4, 6),
                    textcoords="offset points", zorder=6, bbox=dict(facecolor="white", edgecolor="none", alpha=0.7, pad=1))
    if points is not None:
        p = pd.read_csv(points) if isinstance(points, (str, Path)) else pd.DataFrame(points)
        ax.plot(p.x, p.y, "k^", ms=6)
        for r in p.itertuples():
            ax.annotate(getattr(r, "name", ""), (r.x, r.y), fontsize=8, xytext=(3, -9), textcoords="offset points")
    fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax, label="mean depth of the stretch (m)",
                 orientation="horizontal", fraction=0.04, pad=0.12)
    _grid_margin(ax)
    ax.set_aspect("equal")
    _km_axes(ax)
    ax.set_title("Stretches of water along the grid sides (candidates for the open-sea boundary)", fontsize=10)
    fig.tight_layout()
    if file_name:
        fig.savefig(file_name, dpi=150, bbox_inches="tight")
    if table_file:
        from ..common.tables import write_tables

        t = table.copy()
        t["segment_ij"] = t["segment_ij"].astype(str)
        write_tables(table_file, {"stretches": t}, legend={
            "use": "Stretches of consecutive wet nodes along each side of each grid. The open-sea boundary is usually "
                   "the longest, deepest stretch: copy its segment_ij to boundaries: - segment_ij: of the project file",
            "side": "Side of the grid: i = 0 / i = max (columns), j = 0 / j = max (rows); (0, 0) is marked in the figure",
            "segment_ij": "[i1, j1, i2, j2]: first and last node of the stretch (SWAN ix, iy)",
            "nodes / side_nodes": "Wet nodes of the stretch / nodes of the whole side",
            "depth_min, depth_mean, depth_max": f"Depth of the stretch (m); wet = depth > {depmin} m",
            "length_km": "Length of the stretch",
            "x_start … y_end": "Coordinates of its first and last node (those of the grid)",
        })
    return table
