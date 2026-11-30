"""Command line of gcpaths: one subcommand per stage of the pipeline (README.md); each calls the stage's function.

    gcpaths graphs settings.yaml [--run RUN_ID ...] [--cores N] [--force] [--dry-run]     (gcpaths.build_graphs)

Exit code: 0 when every run succeeds, 1 when a run fails, 2 when the settings cannot be used.
"""
from __future__ import annotations

import argparse
import os
import sys

from . import __version__


def main(argv=None):
    ap = argparse.ArgumentParser(prog="gcpaths", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version=f"gcpaths {__version__}")
    sub = ap.add_subparsers(dest="stage", required=True)
    g = sub.add_parser("graphs", help="stage 1: GC-weighted residue graphs from MD trajectories")
    g.add_argument("settings", help="YAML settings file (configs/graphs_tcr_cd3.yaml is an example)")
    g.add_argument("--run", nargs="+", metavar="RUN_ID", help="only these runs (e.g. one run per SLURM array task)")
    g.add_argument("--cores", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "1")),
                   help="cores for the correlation (default: SLURM_CPUS_PER_TASK, else 1)")
    g.add_argument("--force", action="store_true", help="recompute runs that are already complete")
    g.add_argument("--dry-run", action="store_true",
                   help="read and repair the trajectories and print each run's frames and windows; compute and "
                        "write nothing else")
    a = ap.parse_args(argv)
    if a.stage == "graphs":
        from .graphs.config import SettingsError
        from .graphs.run import build_graphs
        from .graphs.store import GuardError
        try:
            result = build_graphs(a.settings, runs=a.run, cores=a.cores, force=a.force, dry_run=a.dry_run)
        except (SettingsError, GuardError, ValueError, OSError) as exc:
            print(f"gcpaths graphs: {exc}", file=sys.stderr)
            return 2
        if result.failed:
            print(f"gcpaths graphs: failed runs: {result.failed}", file=sys.stderr)
        return 0 if result.ok else 1
    return 2


if __name__ == "__main__":
    sys.exit(main())
