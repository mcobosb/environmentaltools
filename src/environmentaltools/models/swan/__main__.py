"""Command line of the SWAN workflow: ``python -m environmentaltools.models.swan <step> swan.yaml``.

Steps (block 1 of the project file, the model, is written into every case by prepare):
    new           create a project: <folder>/swan.yaml (four blocks, an idealised beach that runs) and inputs/
    inspect       1. the grids, before writing the boundaries, in outputs/1_inspect (inspect_dir): grids.png and
                  grids_stretches.xlsx (the stretches of water along their sides, to choose the open-sea boundary);
                  once they are written, also grids_boundaries.png (the forced stretches and the points)
    prepare       2. the cases: create or update them (sea states × variants) and the overview to review them
    run           3. the runs: SWAN in the cases without result (only the active variants; --variant NAME,
                  --case NAME, --filter TEXT for some; --again to repeat)
    postprocess   4. the analysis: tables of all the cases (points, convergence) and maps of the chosen cases
                  (--again for all)
    all           the three steps in a row
"""

import argparse
import sys
from pathlib import Path

from . import inspect_grids, load_config, new_project, plot_grids, postprocess, prepare, run


def main(argv=None):
    parser = argparse.ArgumentParser(prog="python -m environmentaltools.models.swan", description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("step", choices=["new", "inspect", "prepare", "run", "postprocess", "all"])
    parser.add_argument("project", help="project file (swan.yaml); for 'new', the folder of the new project")
    parser.add_argument("--case", action="append", help="only this case (can be repeated)")
    parser.add_argument("--variant", action="append", help="only the cases of this variant (can be repeated)")
    parser.add_argument("--filter", help="only the cases whose name contains this text")
    parser.add_argument("--threads", type=int, help="OpenMP threads of SWAN")
    parser.add_argument("--again", action="store_true", help="repeat finished cases (run) or everything (postprocess)")
    args = parser.parse_args(argv)

    if args.step == "new":
        try:
            new_project(args.project)
        except FileExistsError as exc:
            sys.exit(str(exc))
        return

    import matplotlib

    matplotlib.use("Agg")
    if args.step == "inspect":
        inspect(Path(args.project))
        return
    cfg = load_config(args.project)
    if args.step in ("prepare", "all"):
        prepare(cfg)
    if args.step in ("run", "all"):
        try:
            log = run(cfg, filter=args.filter, cases=args.case, threads=args.threads, force=args.again,
                      variants=args.variant)
        except FileNotFoundError as exc:
            sys.exit(str(exc))
        if len(log) and "ok" in log and not log["ok"].all():
            sys.exit("Some case failed: see screen_*.log and PRINT_* of the case")
    if args.step in ("postprocess", "all"):
        postprocess(cfg, force=args.again)


def inspect(project):
    """Step 6 of the guide: the grids and the stretches of water along their sides, in ``inspect_dir``; with the
    boundaries written, also the forced stretches. The project file is read as it is: its boundaries can be missing."""
    import yaml

    from .config import DEFAULTS

    raw = yaml.safe_load(project.read_text(encoding="utf-8")) or {}
    pts = (raw.get("outputs") or {}).get("points")
    points = project.parent / pts if isinstance(pts, str) and (project.parent / pts).exists() else None
    folder = (project.parent / Path(raw.get("inspect_dir") or DEFAULTS["inspect_dir"]).expanduser()).resolve()
    folder.mkdir(parents=True, exist_ok=True)
    figure, table_file = folder / "grids.png", folder / "grids_stretches.xlsx"
    table = inspect_grids(project, points=points, file_name=figure, table_file=table_file)
    print(table[["grid", "side", "segment_ij", "depth_mean", "length_km"]].to_string(index=False))
    print(f"Grids: {figure}\nStretches: {table_file}\nThe open-sea boundary is usually the longest, deepest "
          "stretch: copy its segment_ij to the boundaries of the outer grid")
    try:
        cfg = load_config(project)
    except ValueError as exc:                           # usually: no boundaries yet
        print(f"Boundaries: not drawn ({exc})")
        return
    f = folder / "grids_boundaries.png"
    plot_grids(cfg).figure.savefig(f, dpi=150, bbox_inches="tight")
    print(f"Boundaries: {f} (forced stretches and points)")


if __name__ == "__main__":
    main()
