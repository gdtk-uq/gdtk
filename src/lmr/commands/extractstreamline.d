/**
 * Module for postprocessing flow-field snapshots, extracting data along streamlines.
 *
 * Authors: RJG
 * Date: 2026-12-11, adapted from extractline.d and the streamline option in src/eilmer/postprocess.d
 */

module lmr.commands.extractstreamline;

import std.algorithm;
import std.array;
import std.conv : to;
import std.format : format;
import std.getopt;
import std.range;
import std.regex : regex, replaceAll;
import std.stdio;
import std.string;

import geom : Vector3;

import lmr.commands.cmdhelper;
import lmr.commands.command;
import lmr.flowsolution;
import lmr.globalconfig;
import lmr.init : initConfiguration;

Command extractStreamlineCmd;

string cmdName = "extract-streamline";

static this()
{
    extractStreamlineCmd.main = &main_;
    extractStreamlineCmd.description = "Extract data along streamlines from flow-field snapshots.";
    extractStreamlineCmd.shortDescription = extractStreamlineCmd.description;
    extractStreamlineCmd.helpMsg = format(
`lmr %s --start-points="x,y,z;..." [options]

Trace streamlines through a flow-field snapshot, starting from one or more
seed points, and report flow field variables in each cell visited.
Works on structured-grid and unstructured-grid blocks.

The default tracing algorithm uses a linear reconstruction of velocity
in each cell (--velocity-interp=linear). To use the cell-average velocity
straight from the finite-volume method, choose --velocity-interp=constant.

One row of output is written per cell visited. The position is the point at which
the streamline entered the cell (or the start point itself, where s=0).
The flow values are the cell averages.
  s    : arc length from the start point, negative upstream
  seed : index of the start point, counting from 0
Streamlines are separated by two blank lines.

Only one snapshot is processed each time that the command is run.
If no options related to snapshot selection are given,
then the default is to process the final snapshot.
The snapshot selected is reported on STDERR.

options ([+] can be repeated):

 -p, --start-points
     seed points for the streamlines, as a string of the form
     "x0,y0,z0;x1,y1,z1;..."
     For 2D simulations, z may be omitted ("x0,y0;...").
     Note that you need the quotes to stop the shell from cutting your command at the semicolon.
     This option is required.

 -d, --direction
     direction for tracing from each start point:
       forward  : downstream, along the velocity
       backward : upstream, against the velocity
       both     : backward and forward, joined at the start point
                  and reported from upstream to downstream
     default:
       --direction=both

 -n, --names
     comma separated list of variable names for reporting
     examples:
       --names=rho,vel.x,vel.y
       --names=rho
     default:
       --names=all
     The output will always start with pos.x, pos.y, (for 3D) pos.z, s, and seed.

 --add-vars
     comma separated array of auxiliary variables to add to the flow solution
     eg. --add-vars=mach,pitot
     Other variables include:
         total-h, total-p, total-T,
         enthalpy, entropy, molef, conc,
         Tvib (for some gas models)
         nrf (non-rotating-frame velocities)
         cyl (cylindrical coordinates: r, theta)

 -s, --snapshot[s]+
     snapshot to process
     Only one snapshot is processed. If the option is repeated,
     the highest-numbered snapshot is selected.
     examples:
       --snapshot=2 : processes snapshot 2
       -s 2 -s 5    : processes snapshot 5 only
     default: none (empty array)

 -f, --final
     process the final snapshot
     default: false

 -o, --output
     write output to a file
     example:
       --output=streamline.txt
     default: none (just write to STDOUT)

 --velocity-interp
     how velocity varies within a cell when tracing:
       linear   : limited linear reconstruction (second-order)
       constant : cell-average velocity (first-order; streamlines close
                  to walls drift toward the wall)
     default:
       --velocity-interp=linear

 --step-fraction
     integration step as a fraction of the smallest cell dimension
     default: 0.25

 --max-steps
     maximum number of integration steps per streamline direction
     default: 1000000

 --max-cells
     maximum number of cells visited per streamline direction
     This stops streamlines that circulate, for example in a recirculation zone.
     A warning is written to STDERR if the limit is reached.
     default: 10000

 -v, --verbose [+]
     Increase verbosity. Diagnostics are written to STDERR.

`, cmdName);

}

int main_(string[] args)
{
    int verbosity = 0;
    int[] snapshots;
    bool finalSnapshot = false;
    string namesStr;
    string outFilename;
    string startPointsStr;
    string directionStr = "both";
    string addVarsStr;
    double stepFraction = 0.25;
    size_t maxSteps = 1_000_000;
    size_t maxCells = 10_000;
    string velInterpStr = "linear";
    try {
        getopt(args,
               config.bundling,
               "v|verbose+", &verbosity,
               "p|start-points|start-point", &startPointsStr,
               "d|direction", &directionStr,
               "n|names", &namesStr,
               "s|snapshots|snapshot", &snapshots,
               "f|final", &finalSnapshot,
               "o|output", &outFilename,
               "add-vars", &addVarsStr,
               "step-fraction", &stepFraction,
               "max-steps", &maxSteps,
               "max-cells", &maxCells,
               "velocity-interp", &velInterpStr
               );
    } catch (Exception e) {
        stderr.writefln("Eilmer %s program quitting.", cmdName);
        stderr.writeln("There is something wrong with the command-line arguments/options.");
        stderr.writeln(e.msg);
        return 1;
    }

    if (verbosity > 0) {
        stderr.writefln("lmr %s: Begin program.", cmdName);
    }

    // Decide on the tracing directions.
    int[] directions;
    switch (directionStr.strip().toLower()) {
    case "forward", "forwards": directions = [1]; break;
    case "backward", "backwards": directions = [-1]; break;
    case "both": directions = [-1, 1]; break;
    default:
        stderr.writefln("lmr %s: Unknown direction '%s'. Use forward, backward or both.", cmdName, directionStr);
        return 1;
    }
    bool linearVelocity;
    switch (velInterpStr.strip().toLower()) {
    case "linear": linearVelocity = true; break;
    case "constant": linearVelocity = false; break;
    default:
        stderr.writefln("lmr %s: Unknown --velocity-interp '%s'. Use linear or constant.", cmdName, velInterpStr);
        return 1;
    }
    if (!(stepFraction > 0.0 && stepFraction <= 1.0)) {
        stderr.writefln("lmr %s: --step-fraction must be in (0, 1], got %g.", cmdName, stepFraction);
        return 1;
    }

    if (maxCells < 1) {
        stderr.writefln("lmr %s: --max-cells must be at least 1.", cmdName);
        return 1;
    }

    // Parse the seed points.
    Vector3[] startPoints;
    startPointsStr = startPointsStr.strip().replaceAll(regex("\""), "");
    foreach (pointStr; startPointsStr.split(";")) {
        pointStr = pointStr.strip();
        if (pointStr.empty) continue; // allow trailing ';'
        auto items = pointStr.split(",").map!(a => a.strip()).array;
        if (items.length < 2 || items.length > 3) {
            stderr.writefln("lmr %s: Each start point requires 2 or 3 values (x,y[,z]).", cmdName);
            stderr.writefln("The problematic string is: %s", pointStr);
            return 1;
        }
        try {
            double x = to!double(items[0]);
            double y = to!double(items[1]);
            double z = (items.length == 3) ? to!double(items[2]) : 0.0;
            startPoints ~= Vector3(x, y, z);
        } catch (Exception e) {
            stderr.writefln("lmr %s: Could not parse start point '%s': %s", cmdName, pointStr, e.msg);
            return 1;
        }
    }
    if (startPoints.empty) {
        stderr.writefln("lmr %s: No start points supplied. Use --start-points=\"x,y,z\".", cmdName);
        return 1;
    }

    string[] addVarsList;
    addVarsStr = addVarsStr.strip().replaceAll(regex("\""), "");
    if (addVarsStr.length > 0) {
        addVarsList = addVarsStr.split(",");
    }
    if (namesStr.empty) { // add default, for when nothing supplied
        namesStr ~= "all";
    }

    initConfiguration(); // To read in GlobalConfig
    auto availSnapshots = determineAvailableSnapshots();
    auto snaps2process = determineSnapshotsToProcess(availSnapshots, snapshots, false, finalSnapshot);
    auto snap = snaps2process[$-1];
    string reason;
    if (snaps2process.length > 1) {
        reason = "latest of the snapshots requested; only one is processed";
    } else if (snapshots.empty && !finalSnapshot) {
        reason = "final snapshot, by default";
    } else if (snapshots.empty) {
        reason = "final snapshot, as requested";
    } else {
        reason = "as requested";
    }
    stderr.writefln("lmr %s: Selecting snapshot %s (%s).", cmdName, snap, reason);

    // We do not want the kdtree: it cannot tell us when a point leaves the domain.
    auto soln = new FlowSolution(to!int(snap), GlobalConfig.nFluidBlocks, -1.0, ".", false);
    bool threeD = canFind(soln.flowBlocks[0].variableNames, "pos.z");
    soln.add_aux_variables(addVarsList);

    // Check all seed points before writing any output.
    foreach (i, p; startPoints) {
        size_t ib, idx;
        if (!soln.locate_point(p, ib, idx, false)) {
            stderr.writefln("lmr %s: Start point %d (%g, %g, %g) is not inside the flow domain.",
                            cmdName, i, p.x.re, p.y.re, p.z.re);
            return 1;
        }
    }

    string[] namesList;
    foreach (var; namesStr.split(",")) {
        var = strip(var);
        if (var.toLower() == "all") {
            foreach (name; soln.flowBlocks[0].variableNames) {
                if (!canFind(["pos.x","pos.y","pos.z"], name)) { namesList ~= name; }
            }
        } else {
            if (canFind(soln.flowBlocks[0].variableNames, var)) {
                namesList ~= var;
            } else {
                stderr.writefln("Ignoring requested variable: %s", var);
                stderr.writeln("This does not appear in list of flow solution variables.");
            }
        }
    }

    // Use stdout if no output filename is supplied,
    // or open a file ready for use if one is.
    File outfile = outFilename.empty() ? stdout : File(outFilename, "w");

    string headerStr = "pos.x pos.y";
    if (threeD) headerStr ~= " pos.z";
    headerStr ~= " s seed";
    foreach (var; namesList) { headerStr ~= " " ~ var; }
    outfile.writeln(headerStr);

    foreach (isl, p0; startPoints) {
        // Two blank lines make each streamline a separate data set (index) for gnuplot.
        if (isl > 0) outfile.write("\n\n");
        StreamlinePoint[] points;
        foreach (dir; directions) {
            string stopReason;
            auto pts = soln.trace_streamline(p0, dir, stopReason, stepFraction, maxSteps,
                                             linearVelocity, maxCells);
            if (verbosity > 0) {
                stderr.writefln("lmr %s: streamline %d, %s: %d cells; stopped because %s.",
                                cmdName, isl, (dir > 0) ? "forward" : "backward",
                                pts.length, stopReason);
            } else if (stopReason.startsWith("maximum number")) {
                stderr.writefln("lmr %s: WARNING: streamline %d, %s: stopped because %s.",
                                cmdName, isl, (dir > 0) ? "forward" : "backward", stopReason);
            }
            if (dir < 0) {
                points = pts.retro.array;
            } else {
                // When joining to a backward trace, skip the shared seed point.
                points ~= points.empty ? pts : pts[1 .. $];
            }
        }
        foreach (pt; points) {
            outfile.write(format("%g %g", pt.pos.x.re, pt.pos.y.re));
            if (threeD) outfile.write(format(" %g", pt.pos.z.re));
            outfile.write(format(" %g %d", pt.s, isl));
            foreach (var; namesList) {
                outfile.write(format(" %g", soln.flowBlocks[pt.ib][var, pt.idx]));
            }
            outfile.write("\n");
        }
    }

    if (verbosity > 0) {
        stderr.writefln("lmr %s: Done.", cmdName);
    }
    outfile.close();
    return 0;
}
