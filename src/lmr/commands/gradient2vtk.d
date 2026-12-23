/**
 * Module for converting Eilmer-native gradient fields to VTK format.
 *
 * Authors: RJG, PJ, KAD, NNG
 * Date: 2024-08-01
 */

module lmr.commands.gradient2vtk;

import std.algorithm.mutation : remove;
import std.algorithm.searching : canFind;
import std.bitmanip;
import std.conv;
import std.file;
import std.format;
import std.getopt;
import std.range;
import std.stdint;
import std.stdio;

import geom;

import lmr.blockio;
import lmr.commands.cmdhelper;
import lmr.commands.command;
import lmr.fileutil;
import lmr.flowsolution;
import lmr.globalconfig;
import lmr.init : initConfiguration;
import lmr.lmrconfig;
import lmr.vtk_writer;

Command gradient2vtkCmd;
string cmdName = "gradient2vtk";

static this()
{
    gradient2vtkCmd.main = &main_;
    gradient2vtkCmd.description = "Convert fields of gradient values to VTK format.";
    gradient2vtkCmd.shortDescription = gradient2vtkCmd.description;
    gradient2vtkCmd.helpMsg = format(
`lmr %s [options]

Convert the gradient values for flow field using one or more snapshots to VTK format.

If no options related to snapshot selection are given,
then the default is to process the final snapshot.

options ([+] can be repeated):

 -s, --snapshot[s]+
     comma separated array of snapshots to process
     This cannot be used together with --all.
     examples:
       --snapshots=1,2,5 : processes snapshots 1, 2 and 5
       --snapshot=2 : processes snapshot 2 only
       --snapshot 1  --snapshot 4 : processes snapshots 1 and 4
     default: final snapshot


 -f, --final
     process the final snapshot
     default: false

 -a, --all
     process all snapshots
     default: false

 -b, --binary-format
     selects binary format for output
     default: false

 -v, --verbose [+]
     Increase verbosity during preparation and writing of VTK files.

`, cmdName);

}

int main_(string[] args)
{
    double[][] data;
    string[] variables;
    string fileFmt;
    int nBlocks;

    int verbosity = 0;
    int[] snapshots;
    bool finalSnapshot = false;
    bool allSnapshots = false;
    bool binaryFormat = false;
    try {
        getopt(args,
               config.bundling,
               "v|verbose+", &verbosity,
               "s|snapshots|snapshot", &snapshots,
               "f|final", &finalSnapshot,
               "a|all", &allSnapshots,
               "b|binary-format", &binaryFormat);
    } catch (Exception e) {
        writefln("Eilmer %s program quitting.", cmdName);
        writeln("There is something wrong with the command-line arguments/options.");
        writeln(e.msg);
        return 1;
    }

    if (verbosity > 0) writefln("lmr %s: Begin program.", cmdName);

    initConfiguration(); // To read in GlobalConfig
    nBlocks = GlobalConfig.nFluidBlocks;
    fileFmt = GlobalConfig.field_format;
    variables = readVariablesFromMetadata(lmrCfg.gradientMetadataFile); 

    auto availSnapshots = determineAvailableSnapshots();
    if (canFind(snapshots, 0)) {
        throw new SnapshotSelectionException(
            "Snapshot 0 cannot be processed because it is the initial condition, which has no gradient values.");
    }
    auto snaps2process = determineSnapshotsToProcess(availSnapshots, snapshots, allSnapshots, finalSnapshot);

    /*
     * Now write vtk files for each snapshot
     */
    if (verbosity > 0) writefln("lmr %s: Writing VTK files to disk.", cmdName);

    ensure_directory_is_present(lmrCfg.vtkDir);
    File pvdFile = begin_PVD_file(lmrCfg.vtkDir~"/"~lmrCfg.gradientPrefix~".pvd");
    foreach (snap; snaps2process) {
        // We can't process snapshot 0000, no gradient values computed
        if (snap == format(lmrCfg.snapshotIdxFmt, 0))
            continue;
        if (verbosity > 1) writefln("lmr %s: Writing snapshot %s to disk.", cmdName, snap);
        // We need to load a flow solution to get access to the grid and number of cells
        auto soln = new FlowSolution(to!int(snap), GlobalConfig.nFluidBlocks);
        string pvtuFileName = lmrCfg.gradientPrefix ~ "-" ~ snap ~ ".pvtu";
        File pvtuFile = begin_PVTU_file(lmrCfg.vtkDir ~ "/" ~ pvtuFileName, variables);
        foreach (jb; 0 .. nBlocks) {
            readValuesFromFile(data, gradientFilename(to!int(snap), jb), variables, soln.flowBlocks[jb].ncells, fileFmt);
            if (verbosity > 2) writefln("lmr %s: Writing block %d for snapshot %s to disk.", cmdName, jb, snap);
            string vtuFileName = lmrCfg.gradientPrefix ~ "-" ~ format(lmrCfg.blkIdxFmt, jb) ~ "-" ~ snap ~ ".vtu";
            add_dataset_to_PVD_file(pvdFile, to!double(snap), vtuFileName);
            add_piece_to_PVTU_file(pvtuFile, vtuFileName);
            writeVTUfile(data, soln.gridBlocks[jb], variables, lmrCfg.vtkDir~"/"~vtuFileName, binaryFormat);
        }
        finish_PVTU_file(pvtuFile);
    }
    finish_PVD_file(pvdFile);

    if (verbosity > 0) writefln("lmr %s: Done.", cmdName);

    return 0;
}
