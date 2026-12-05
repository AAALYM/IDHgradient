"""Canonical paths for the 011 workflow on this Windows workstation."""

from __future__ import annotations

import json
import os
from pathlib import Path


# Resolve the source checkout and local analysis inputs independently of cwd.
MODULE_DIR = Path(__file__).resolve().parent
REPO_ROOT = MODULE_DIR.parent
PROJECT_ROOT = REPO_ROOT.parent
PYTHON_ENV = PROJECT_ROOT / "009_trajectory_robustness" / ".venv"
PYTHON_EXE = PYTHON_ENV / "Scripts" / "python.exe"

# Reuse the installed R runtime and the project-owned R package library.
R_PREFIX = Path(r"C:\VisiumHD\r\envs\seurat6")
R_HOME = R_PREFIX / "lib" / "R"
RSCRIPT = R_HOME / "bin" / "x64" / "Rscript.exe"
R_LIBRARY = PROJECT_ROOT / "009_trajectory_robustness" / ".R"
R_TEMP_ROOT = R_PREFIX / "tmp_011_phase1"
R_LOCAL_LIBRARY = R_TEMP_ROOT / "011_R_library"

# Keep micromamba's cache in its existing C:\VisiumHD root, not the user profile.
MAMBA_ROOT = Path(r"C:\VisiumHD\r")
MAMBA_CACHE = MAMBA_ROOT / "pkgs"


# Prepare a stable R environment for ordinary PowerShell child processes.
def build_r_environment() -> dict[str, str]:
    # Keep the persistent 011 package library beside the existing R runtime.
    R_TEMP_ROOT.mkdir(parents=True, exist_ok=True)
    R_LOCAL_LIBRARY.mkdir(parents=True, exist_ok=True)
    environment = os.environ.copy()
    environment["IDHGRADIENT_DATA_ROOT"] = str(PROJECT_ROOT)
    environment["R_HOME"] = str(R_HOME)
    environment["R_ARCH"] = "/x64"
    environment["R_LIBS_USER"] = str(R_LIBRARY)
    environment["R_LIBS"] = str(R_LOCAL_LIBRARY)
    environment["TEMP"] = str(R_TEMP_ROOT)
    environment["TMP"] = str(R_TEMP_ROOT)
    environment["TMPDIR"] = str(R_TEMP_ROOT)
    environment["MAMBA_ROOT_PREFIX"] = str(MAMBA_ROOT)
    environment["CONDA_PKGS_DIRS"] = str(MAMBA_CACHE)
    dll_paths = [
        R_HOME / "bin" / "x64",
        R_HOME / "bin",
        R_PREFIX / "Library" / "bin",
        R_PREFIX / "Scripts",
        R_PREFIX / "bin",
    ]
    environment["PATH"] = os.pathsep.join([*(str(path) for path in dll_paths), environment.get("PATH", "")])
    return environment


# Check configured paths before a run and print a reviewable machine summary.
def main() -> None:
    paths = {
        "project_root": PROJECT_ROOT,
        "repository_root": REPO_ROOT,
        "python_executable": PYTHON_EXE,
        "r_prefix": R_PREFIX,
        "r_home": R_HOME,
        "rscript": RSCRIPT,
        "r_library": R_LIBRARY,
        "r_temp_root": R_TEMP_ROOT,
        "r_local_library": R_LOCAL_LIBRARY,
        "mamba_root": MAMBA_ROOT,
        "mamba_cache": MAMBA_CACHE,
    }
    print(json.dumps({key: {"path": str(value), "exists": value.exists()} for key, value in paths.items()}, indent=2))


if __name__ == "__main__":
    main()
