# Author: Rowan J. Gollan
# Date: 2026-12-21
#
# Integration tests for the temporal manufactured solution.

import pytest
import subprocess
import filecmp
import shutil
import os
import runpy
import gzip
import yaml
import numpy as np

pytestmark = pytest.mark.mpi

# This is used to change to local directory so that subprocess runs nicely.
@pytest.fixture(autouse=True)
def change_test_dir(request, monkeypatch):
    monkeypatch.chdir(request.fspath.dirname)

expected_order = 2.0
order_tol = 0.05
par_dir = "parallel-bdf2"
ref_dir = "ref-snapshots"
nib, njb = 2, 2
rel_tol = 1.0e-8
ref = {}

def test_order_of_accuracy_bdf2():
    cmd = 'lmr-verify --norms="rho" --case-tag="bdf2"'
    proc = subprocess.run(cmd, shell=True)
    assert proc.returncode == 0, "Failed during: " + cmd
    with open("case-bdf2/observed-order-case-bdf2.dat") as f:
        order = float(f.readlines()[1].split()[2])
    print(f"Observed order of accuracy for rho: {order:.3f}")
    assert order == pytest.approx(expected_order, abs=order_tol)

def final_step(proc):
    steps = 0
    for line in proc.stdout.split("\n"):
        if line.find("FINAL-STEP") != -1:
            steps = int(line.split()[1])
    return steps

def run_from_initial_condition(cmd, ntasks=nib*njb):
    env = dict(os.environ, LMR_MPI_TASKS=str(ntasks))
    proc = subprocess.run("make prep-sim".split(), capture_output=True, text=True, env=env)
    assert proc.returncode == 0, "Failed during: make prep-sim"
    proc = subprocess.run(cmd.split(), capture_output=True, text=True)
    assert proc.returncode == 0, "Failed during: " + cmd
    return final_step(proc)

def final_fields():
    with open("lmrsim/snapshots/fluid.metadata") as f:
        variables = yaml.safe_load(f)["variables"]
    final_snap = max(d for d in os.listdir("lmrsim/snapshots") if d.isdigit())
    snap_dir = os.path.join("lmrsim/snapshots", final_snap)
    fields = []
    for fname in sorted(n for n in os.listdir(snap_dir) if n.startswith("fluid-")):
        with gzip.open(os.path.join(snap_dir, fname), "rt") as f:
            data = np.loadtxt(f)
        fields.append(dict(zip(variables, data.reshape((len(variables), -1)))))
    return fields

def assert_identical_to_reference():
    cmp = filecmp.dircmp(ref_dir, "lmrsim/snapshots", ignore=["restart-metadata", "snapshot-times-metadata"])
    def check(d):
        assert not d.left_only and not d.right_only, "Snapshot files differ in number."
        _, mismatch, errors = filecmp.cmpfiles(d.left, d.right, d.common_files, shallow=False)
        assert not mismatch and not errors, "Snapshot files differ: " + str(mismatch + errors)
        for sub in d.subdirs.values():
            check(sub)
    check(cmp)

def assert_close_to_reference():
    fields = final_fields()
    assert len(fields) == len(ref["fields"])
    for blk, ref_blk in zip(fields, ref["fields"]):
        for var, ref_val in ref_blk.items():
            if var == "dt_local":
                continue
            scale = max(abs(ref_val).max(), 1.0e-30)
            diff = abs(blk[var] - ref_val).max()/scale
            assert diff < rel_tol, f"{var} differs from reference by {diff:.3e}"

@pytest.mark.short
def test_prep_parallel():
    with open("cases.yml") as f:
        case = next(c for c in yaml.safe_load_all(f) if c["tag"] == "bdf2")
    dt = runpy.run_path("grid-levels.py")["gridLevels"][0]["dt"]
    shutil.rmtree(par_dir, ignore_errors=True)
    os.makedirs(par_dir)
    with open("common/FILES_TO_COPY") as f:
        for fname in f.read().split():
            shutil.copy(os.path.join("common", fname), par_dir)
    with open(os.path.join(par_dir, "config.txt"), "w") as f:
        for param, value in case.items():
            f.write(f"{param} = {value!r}\n")
        f.write(f"dt = {dt!r}\n")
        f.write(f"nib = {nib}\nnjb = {njb}\n")
    os.chdir(par_dir)
    proc = subprocess.run("make prep-grid".split())
    assert proc.returncode == 0, "Failed during: make prep-grid"

@pytest.mark.short
def test_run_serial():
    os.chdir(par_dir)
    ref["steps"] = run_from_initial_condition("lmr run --max-cpus=1")
    assert ref["steps"] > 0, "Failed to report final step."
    ref["fields"] = final_fields()
    shutil.rmtree(ref_dir, ignore_errors=True)
    shutil.copytree("lmrsim/snapshots", ref_dir)

@pytest.mark.short
@pytest.mark.parametrize("ncpus", [2, 4])
def test_run_shared(ncpus):
    os.chdir(par_dir)
    steps = run_from_initial_condition(f"lmr run --max-cpus={ncpus}")
    assert steps == ref["steps"], "Failed to take same number of steps as serial run."
    assert_identical_to_reference()

@pytest.mark.parametrize("nranks", [2, 4])
def test_run_mpi(nranks):
    os.chdir(par_dir)
    steps = run_from_initial_condition(f"mpirun -np {nranks} lmrZ-mpi-run", nranks)
    assert steps == ref["steps"], "Failed to take same number of steps as serial run."
    assert_close_to_reference()

@pytest.mark.short
def test_cleanup():
    cmd = "make clean"
    proc = subprocess.run(cmd.split())
    assert proc.returncode == 0, "Failed during: " + cmd
    shutil.rmtree(par_dir, ignore_errors=True)
