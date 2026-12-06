"""Version and configuration identities for investigation manifests."""

from hashlib import sha256
from importlib.metadata import distributions
from importlib.resources import files
import json
import os
from pathlib import Path
import platform
import subprocess

import eccodes
import pyproj
import h5py


def processing_environment(plan, bounds, stations, package, registry):
    build = files("wxanalysis").joinpath("_build_provenance.json")
    meta = json.loads(build.read_text()) if build.is_file() else {}
    checkout = Path(__file__).resolve().parents[2]
    if (checkout / ".git").exists():
        meta["git_commit"] = subprocess.check_output(["git", "-C", str(checkout), "rev-parse", "HEAD"],
                                                      text=True).strip()
        meta["source_dirty"] = bool(subprocess.check_output(
            ["git", "-C", str(checkout), "status", "--porcelain", "--untracked-files=no"], text=True).strip())
        lock = checkout / "requirements-lock.txt"
        if lock.is_file():
            meta["lock_sha256"] = sha256(lock.read_bytes()).hexdigest()
    config = {"models": {model: spec for model, spec, _, _ in plan}, "bounds": bounds,
              "stations": stations, "package": package, "registry": registry}
    return {
        "git_commit": meta.get("git_commit") or os.environ.get("WXANALYSIS_BUILD_COMMIT"),
        "source_dirty": meta.get("source_dirty"),
        "lock_sha256": meta.get("lock_sha256"),
        "effective_configuration_sha256": sha256(json.dumps(config, sort_keys=True).encode()).hexdigest(),
        "python": platform.python_version(), "platform": platform.platform(),
        "dependencies": dict(sorted((dist.metadata["Name"], dist.version) for dist in distributions())),
        "eccodes": {"api_version": eccodes.codes_get_api_version(), "definitions_path": eccodes.codes_definition_path(),
                    "samples_path": eccodes.codes_samples_path(), "library_path": eccodes.codes_get_library_path(),
                    "definitions_override": os.environ.get("ECCODES_DEFINITION_PATH")},
        "proj": {key: pyproj.database.get_database_metadata(key) for key in
                 ("PROJ.VERSION", "PROJ_DATA.VERSION", "EPSG.VERSION", "EPSG.DATE")},
        "proj_data_path": pyproj.datadir.get_data_dir(),
        "hdf5_version": h5py.version.hdf5_version,
    }
