# Author: Rowan J. Gollan
# Date: 2026-12-22
#
# Tests for the extract-streamline command, using flow fields with known streamlines.
# The flow solver is not run; we trace streamlines through the initial snapshot.
# Note that the tests are not independent and must be run in order of appearance.

import pytest
import subprocess
import math

# Mark this for inclusion in 'short' test run
pytestmark = pytest.mark.short

# This is used to change to local directory so that subprocess runs nicely.
@pytest.fixture(autouse=True)
def change_test_dir(request, monkeypatch):
    monkeypatch.chdir(request.fspath.dirname)

def read_points(text):
    """Return a list of dictionaries, one for each row of data."""
    lines = [line for line in text.split("\n") if line.strip()]
    names = lines[0].split()
    return [dict(zip(names, map(float, line.split()))) for line in lines[1:]]


def test_prep_gas():
    cmd = "lmr prep-gas -i ideal-air.lua -o ideal-air.gas"
    proc = subprocess.run(cmd.split())
    assert proc.returncode == 0, "Failed during: " + cmd

def test_prep_grid_uniform():
    cmd = "lmr prep-grid --job=uniform.lua"
    proc = subprocess.run(cmd.split(), capture_output=True, text=True)
    assert proc.returncode == 0, "Failed during: " + cmd

def test_init_uniform():
    cmd = "lmr prep-sim --job=uniform.lua"
    proc = subprocess.run(cmd.split(), capture_output=True, text=True)
    assert proc.returncode == 0, "Failed during: " + cmd

def test_uniform_flow_reaches_outlet():
    cmd = "lmr extract-streamline --start-points=0.05,0.5 --direction=forward --names=vel.x"
    proc = subprocess.run(cmd.split(), capture_output=True, text=True)
    assert proc.returncode == 0, "Failed during: " + cmd
    points = read_points(proc.stdout)
    for pt in points:
        y = 0.5 + 0.2*(pt['pos.x'] - 0.05)
        assert abs(pt['pos.y'] - y) < 1.0e-5, "Failed to follow the straight streamline."
    # The last cell visited is entered through its lower edge, y=0.65, at x=0.8.
    # That cell extends to the outlet at x=1.
    assert abs(points[-1]['pos.x'] - 0.8) < 0.02, "Failed to trace to the outlet."

def test_cleanup_uniform():
    cmd = "rm -r ./lmrsim"
    proc = subprocess.run(cmd.split())
    assert proc.returncode == 0, "Failed during: " + cmd

def test_prep_grid_vortex():
    cmd = "lmr prep-grid --job=vortex.lua"
    proc = subprocess.run(cmd.split(), capture_output=True, text=True)
    assert proc.returncode == 0, "Failed during: " + cmd

def test_init_vortex():
    cmd = "lmr prep-sim --job=vortex.lua"
    proc = subprocess.run(cmd.split(), capture_output=True, text=True)
    assert proc.returncode == 0, "Failed during: " + cmd

def test_vortex_keeps_radius():
    # 200 cells is more than two trips around the vortex.
    cmd = "lmr extract-streamline --start-points=0.5,0.01 --direction=forward --names=p --max-cells=200"
    proc = subprocess.run(cmd.split(), capture_output=True, text=True)
    assert proc.returncode == 0, "Failed during: " + cmd
    points = read_points(proc.stdout)
    expected_radius = math.hypot(0.5, 0.01)
    assert points[-1]['s'] > 2*(2*math.pi*expected_radius), "Failed to go around the vortex twice."
    for pt in points:
        radius = math.hypot(pt['pos.x'], pt['pos.y'])
        assert abs(radius - expected_radius)/expected_radius < 0.001, \
            "Failed to follow the circular streamline."

def test_max_cells_limit():
    cmd = "lmr extract-streamline --start-points=0.5,0.01 --names=p --max-cells=20"
    proc = subprocess.run(cmd.split(), capture_output=True, text=True)
    assert proc.returncode == 0, "Failed during: " + cmd
    # There are 20 cells in each direction, with the start point being common to both.
    assert len(read_points(proc.stdout)) == 39, "Failed to stop at the maximum number of cells."
    assert proc.stderr.count("WARNING") == 2, "Failed to warn for both directions."
    assert "maximum number of cells (20) reached" in proc.stderr, "Failed to give reason for stopping."

def test_output_format():
    start_points = [(0.5, 0.01), (0.3, 0.2)]
    cmd = "lmr extract-streamline --start-points=0.5,0.01;0.3,0.2 --names=p,vel.x --max-cells=5"
    proc = subprocess.run(cmd.split(), capture_output=True, text=True)
    assert proc.returncode == 0, "Failed during: " + cmd
    assert proc.stdout.split("\n")[0].split() == ['pos.x', 'pos.y', 's', 'seed', 'p', 'vel.x'], \
        "Failed to see expected names of columns."
    assert proc.stdout.count("\n\n\n") == 1, "Failed to separate streamlines with two blank lines."
    points = read_points(proc.stdout)
    for i, (x, y) in enumerate(start_points):
        streamline = [pt for pt in points if pt['seed'] == i]
        assert len(streamline) == 9, "Failed to see correct number of points."
        s = [pt['s'] for pt in streamline]
        assert s == sorted(s) and s[0] < 0.0 < s[-1], "Failed to order points from upstream to downstream."
        start = [pt for pt in streamline if pt['s'] == 0.0]
        assert len(start) == 1, "Failed to see start point once only."
        assert abs(start[0]['pos.x'] - x) < 1.0e-6 and abs(start[0]['pos.y'] - y) < 1.0e-6, \
            "Failed to see correct start point."

def test_missing_snapshot():
    cmd = "lmr extract-streamline --start-points=0.5,0.01 --snapshot=99"
    proc = subprocess.run(cmd.split(), capture_output=True, text=True)
    assert proc.returncode == 1, "Failed to signal an error for a missing snapshot."
    assert "Requested snapshot not available: 99." in proc.stderr, "Failed to report the missing snapshot."
    assert len(proc.stderr.strip().split("\n")) == 1, "Failed to limit the report to one line."

def test_cleanup_vortex():
    cmd = "rm -r ./lmrsim"
    proc = subprocess.run(cmd.split())
    assert proc.returncode == 0, "Failed during: " + cmd
    cmd = "rm ideal-air.gas"
    proc = subprocess.run(cmd.split())
    assert proc.returncode == 0, "Failed during: " + cmd
