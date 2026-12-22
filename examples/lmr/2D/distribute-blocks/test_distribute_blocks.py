# Author: Rowan J. Gollan
# Date: 2026-12-22
#
# Tests for the distribute-blocks and load-balance commands.
# The flow solver is not run here. See test_distribute_blocks_mpi.py for that.

import pytest
import subprocess
import shutil
import os

pytestmark = pytest.mark.short

# Number of cells in each block: 8 fluid blocks, then 4 solid blocks.
n_fluid = 8
cells = [240, 140, 120, 70, 120, 70, 72, 42, 100, 50, 50, 30]

# Each test works in its own copy of the case, in a temporary directory.
@pytest.fixture(autouse=True)
def prepared_case(request, tmp_path, monkeypatch):
    for name in ["job.lua", "ideal-air.lua", "makefile"]:
        shutil.copy(os.path.join(request.fspath.dirname, name), tmp_path)
    monkeypatch.chdir(tmp_path)
    run_ok("make prep")

def run(cmd, **env):
    return subprocess.run(cmd.split(), capture_output=True, text=True, env=dict(os.environ, **env))

def run_ok(cmd, **env):
    proc = run(cmd, **env)
    assert proc.returncode == 0, "Failed during: " + cmd + "\n" + proc.stdout + proc.stderr

def read_text(fname):
    with open(fname) as f:
        return f.read()

def read_map():
    """Return the MPI task for each block."""
    lines = read_text("lmrsim/mpimap").splitlines()
    assert lines[0] == "# indx mpiTask"
    blks, tasks = zip(*[map(int, line.split()) for line in lines[1:]])
    assert list(blks) == list(range(len(cells))), "Failed to see each block once and in order."
    return list(tasks)

def loads(tasks, ntasks):
    return [sum(c for c, t in zip(cells, tasks) if t == task) for task in range(ntasks)]

@pytest.mark.parametrize("dist", ["load-balance", "round-robin"])
@pytest.mark.parametrize("ntasks, preassign", [(3, ""), (8, ""), (3, "0:2,7:0,8:1")])
def test_matches_job_script(ntasks, preassign, dist):
    run_ok("lmr prep-sim", LMR_MPI_TASKS=str(ntasks), LMR_MPI_DIST=dist, LMR_MPI_PREASSIGN=preassign)
    lua_tasks = read_map()
    run_ok("lmr prep-sim") # to put back the default map
    run_ok(f"lmr distribute-blocks -n {ntasks} -d {dist}" + (f" -p {preassign}" if preassign else ""))
    tasks = read_map()
    if dist == "round-robin":
        assert tasks == lua_tasks
    else:
        # Blocks of equal size may be in a different order, so compare loads.
        assert loads(tasks, ntasks) == loads(lua_tasks, ntasks)
    for pair in filter(None, preassign.split(",")):
        blk, task = map(int, pair.split(":"))
        assert tasks[blk] == task, "Failed to keep preassigned block on its task."
    assert set(tasks[:n_fluid]) == set(range(ntasks)), "Failed to give every task a fluid block."

def test_backup_is_previous_map():
    for ntasks in [2, 3]:
        previous = read_text("lmrsim/mpimap")
        run_ok(f"lmr load-balance --ntasks={ntasks}")
        assert read_text("lmrsim/mpimap") != previous, "Failed to change map."
        assert read_text("lmrsim/mpimap.bak") == previous, "Failed to save previous map."

def test_sweep_alone():
    original = read_text("lmrsim/mpimap")
    run_ok("lmr load-balance --sweep=1,8")
    assert read_text("lmrsim/mpimap") == original, "Failed to leave map alone."
    assert not os.path.exists("lmrsim/mpimap.bak")
    lines = read_text("load-balance-report.txt").splitlines()
    assert lines[0].split() == ["ntasks", "delta-cell-count", "packing-quality", "speedup"]
    rows = [[float(item) for item in line.split()] for line in lines[1:]]
    assert [row[0] for row in rows] == list(range(1, 9))
    # Worked out by hand: loads of 560 and 544 cells for 2 tasks.
    assert rows[1] == pytest.approx([2, 16, 1 - 16/560, 1104/560], abs=1.0e-6)

@pytest.mark.parametrize("args, reason", [
    ("", "--ntasks is required"),
    ("-n -2", "--ntasks must be at least 1"), # checks that the minus sign is not lost
    ("--ntasks=9", "more than the number of fluid blocks"),
    ("--ntasks=2 --dist=biggest", "Unknown --dist"),
    ("--ntasks=2 --preassign=0", "Could not parse --preassign"),
    ("--ntasks=2 --preassign=0:2", "task must be in the range"),
    ("--ntasks=8 --preassign=0:0,1:0", "without a fluid block"),
    ("--sweep=4,2", "--sweep range"),
])
def test_bad_options(args, reason):
    original = read_text("lmrsim/mpimap")
    proc = run("lmr distribute-blocks " + args)
    assert proc.returncode == 1
    assert reason in proc.stderr
    assert read_text("lmrsim/mpimap") == original, "Failed to leave map alone."
    assert not os.path.exists("lmrsim/mpimap.bak")
    assert not os.path.exists("load-balance-report.txt")
