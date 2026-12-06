"""Embed source revision and dependency lock identity in built wheels."""

import hashlib
import json
from pathlib import Path
import subprocess

from setuptools import setup
from setuptools.command.build_py import build_py


class BuildWithProvenance(build_py):
    def run(self):
        super().run()
        root = Path(__file__).resolve().parent
        commit = None
        if (root / ".git").exists():
            commit = subprocess.check_output(
                ["git", "-C", str(root), "rev-parse", "HEAD"], text=True).strip()
        lock = root / "requirements-lock.txt"
        metadata = {"git_commit": commit, "lock_sha256": hashlib.sha256(lock.read_bytes()).hexdigest()
                    if lock.is_file() else None}
        (Path(self.build_lib) / "wxanalysis" / "_build_provenance.json").write_text(json.dumps(metadata))


setup(cmdclass={"build_py": BuildWithProvenance})
