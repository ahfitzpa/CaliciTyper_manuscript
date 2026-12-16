"""Path resolution for the CaliciTyper benchmarking repository.

This repository holds the scripts used to benchmark CaliciTyper and generate
figures. The tool itself is installed separately (`pip install calicityper`,
or an editable install of a checkout) and the benchmark datasets are archived
on Zenodo.

Three roots, all overridable, so a script can be run anywhere without editing:

  TOOL_REPO  the CaliciTyper checkout, for files that belong to the tool and
             not to this repository -- chiefly `validation/`, which holds the
             published tables the reference set is generated from.
             $CALICITYPER_REPO, else ../../calicityper beside this repository.
  DATA       benchmark inputs: downloaded sequence panels, build products.
             $CALICITYPER_BENCH_DATA, else <repo>/data.
  OUTPUTS    scored benchmark outputs, the ones deposited as
             benchmarking-datasets-<version>.tar.gz.
             $CALICITYPER_BENCH_OUT, else <repo>/outputs.

Importing the package needs no path manipulation: it is a dependency of this
repository, so `import calicityper` resolves through the environment. A script
that still inserts a repository root into `sys.path` is reaching for a layout
that no longer exists.
"""
from __future__ import annotations

import os
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent.parent


def _env(name, default):
    v = os.environ.get(name)
    return Path(v).expanduser().resolve() if v else default


TOOL_REPO = _env("CALICITYPER_REPO", REPO.parent / "calicityper")
DATA = _env("CALICITYPER_BENCH_DATA", REPO / "data")
OUTPUTS = _env("CALICITYPER_BENCH_OUT", REPO / "outputs")
VALIDATION = TOOL_REPO / "validation"


def require_tool_repo(what):
    """Fail clearly rather than with a confusing FileNotFoundError later."""
    if not TOOL_REPO.exists():
        raise SystemExit(
            f"{what} needs the CaliciTyper checkout, which is not at {TOOL_REPO}. "
            f"Set CALICITYPER_REPO to it.")
    return TOOL_REPO
