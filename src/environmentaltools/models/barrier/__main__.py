"""Command line of the BARRIER workflow: ``python -m environmentaltools.models.barrier <step> barrier.yaml``.

Steps:
    new           create a project: <folder>/barrier.yaml (four blocks, an idealised channel that runs) and inputs/
    base          the base case from the sections 'geometry', 'parameters' and 'simulation' (only what changed)
    prepare       create or update the cases of the list and the overview to review them
    run           run BARRIER in the cases without result (--case NAME for some, --again to repeat)
    postprocess   the analysis of the new results (--again for all), in three modes, each with its section of
                  block 4: extract (series at points), compare (pairs of runs) and observations (the cases against
                  them); 'postprocess barrier.yaml <mode>' does only that one
    all           every step in a row (base only if the project has one of those sections)
"""

import argparse
import sys

from . import load_project, new_project, postprocess, prepare, prepare_base, run
from .postprocess import MODES


def main(argv=None):
    parser = argparse.ArgumentParser(prog="python -m environmentaltools.models.barrier", description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("step", choices=["new", "base", "prepare", "run", "postprocess", "all"])
    parser.add_argument("project", help="project file (barrier.yaml); for 'new', the folder of the new project")
    parser.add_argument("mode", nargs="?", choices=MODES,
                        help="postprocess: only this mode (extract, compare or observations)")
    parser.add_argument("--case", action="append", help="only this case (can be repeated)")
    parser.add_argument("--again", action="store_true",
                        help="write the base case again (base), repeat finished cases (run) or all of them (postprocess)")
    args = parser.parse_args(argv)
    if args.mode and args.step != "postprocess":
        parser.error(f"'{args.mode}' is a mode of postprocess, not of {args.step}")

    if args.step == "new":
        try:
            new_project(args.project)
        except FileExistsError as exc:
            sys.exit(str(exc))
        return

    import matplotlib

    matplotlib.use("Agg")
    project = load_project(args.project)
    if args.step == "base" or (args.step == "all" and (project["geometry"] or project["parameters"]
                                                       or project["simulation"])):
        prepare_base(project, force=args.again and args.step == "base")
    if args.step in ("prepare", "all"):
        prepare(project)
    if args.step in ("run", "all"):
        try:
            log = run(project, cases=args.case, force=args.again)
        except FileNotFoundError as exc:
            sys.exit(str(exc))
        if len(log) and not log["ok"].all():
            sys.exit("Some case failed: see barrier_console.txt in its results folder")
    if args.step in ("postprocess", "all"):
        postprocess(project, cases=args.case, force=args.again, mode=args.mode)


if __name__ == "__main__":
    main()
