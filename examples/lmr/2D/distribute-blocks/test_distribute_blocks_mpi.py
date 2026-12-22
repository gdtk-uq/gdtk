# Author: Rowan J. Gollan
# Date: 2026-12-22
#
# Run the flow solver with a number of MPI tasks that is different to
# the number in the job script, after using the distribute-blocks command.
#
# This is separate from test_distribute_blocks.py so that only this test
# needs to be run on its own.

import pytest
import subprocess
import shutil
import os

pytestmark = pytest.mark.mpi

@pytest.mark.short
def test_run_with_new_map(request, tmp_path, monkeypatch):
    for name in ["job.lua", "ideal-air.lua", "makefile"]:
        shutil.copy(os.path.join(request.fspath.dirname, name), tmp_path)
    monkeypatch.chdir(tmp_path)
    for cmd in ["make prep", "lmr distribute-blocks --ntasks=3", "mpirun -np 3 lmr-mpi-run"]:
        proc = subprocess.run(cmd.split(), capture_output=True, text=True)
        assert proc.returncode == 0, "Failed during: " + cmd + "\n" + proc.stdout + proc.stderr
    assert "FINAL-STEP: 10\n" in proc.stdout, "Failed to take all steps."
