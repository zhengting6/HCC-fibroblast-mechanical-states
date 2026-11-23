#!/usr/bin/env python3
"""Python wrapper for the Block 06 CellChat workflow."""

from __future__ import annotations

import subprocess
from pathlib import Path


def find_project_root(start: Path) -> Path:
    current = start.resolve()
    for candidate in (current, *current.parents):
        if (candidate / "analysis").is_dir() and (candidate / "data").is_dir():
            return candidate
    raise RuntimeError(
        "Could not auto-detect the LIHC project root. Run this script from inside the project."
    )


PROJECT_ROOT = find_project_root(Path(__file__).resolve())
STRICT_R_SCRIPT = (
    PROJECT_ROOT / "analysis" / "block06_state_resolved_communication" / "run_block06_cellchat.R"
)


def main() -> None:
    subprocess.run(["Rscript", str(STRICT_R_SCRIPT)], cwd=PROJECT_ROOT, check=True)


if __name__ == "__main__":
    main()
