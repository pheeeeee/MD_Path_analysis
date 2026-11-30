"""gcpaths: MD trajectory -> generalized-correlation residue graphs -> optimal paths -> analysis -> report.

    import gcpaths
    result = gcpaths.build_graphs("settings.yaml", cores=8)     # stage 1: GC-weighted graphs into folder A
"""

__version__ = "0.1.0"

from .graphs.run import GraphsResult, build_graphs  # noqa: E402  (after __version__, which run.py imports)

__all__ = ["__version__", "build_graphs", "GraphsResult"]
