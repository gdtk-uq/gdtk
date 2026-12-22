/**
 * Module for distributing blocks to MPI tasks after the prep-sim stage.
 * The load-balance command is the same, but always uses the load-balance distribution.
 *
 * There are two commands in this file because they are strongly related.
 *
 * 1. distribute-blocks
 *    This is the command-line equivalent of mpiDistributeBlocks function.
 * 2. load-balance
 *    This is a subset command that always selects "load-balance" as the distribution type.
 *    This provides the functionality that the tool e4loadbalance did.
 *  
 * Authors: RJG
 * Date: 2026-12-22, adapted from src/eilmer/loadbalance.d (by RJG and PJ)
 *                   and mpiDistributeBlocks in lua-modules/mpi.lua
 */

module lmr.commands.distributeblocks;

import std.algorithm;
import std.array;
import std.conv : to;
import std.file;
import std.format : format, formattedWrite;
import std.getopt;
import std.range : iota;
import std.stdio;
import std.string;
import std.typecons : Tuple, tuple;

import lmr.commands.command;
import lmr.fluidblock : FluidBlock;
import lmr.globalconfig;
import lmr.globaldata : globalBlocks;
import lmr.init : initConfiguration;
import lmr.lmrconfig : lmrCfg;
import lmr.solid.ssolidblock : SSolidBlock;

Command distributeBlocksCmd;
Command loadBalanceCmd;

static this()
{
    distributeBlocksCmd.main = &main_;
    distributeBlocksCmd.description = "Distribute blocks to MPI tasks, round-robin or balancing the load.";
    distributeBlocksCmd.shortDescription = distributeBlocksCmd.description;
    distributeBlocksCmd.helpMsg = helpMessage("distribute-blocks", distributeBlocksCmd.description,
` -d, --dist
     how to distribute blocks:
       round-robin  : in block order, to each task in turn ("uniform" means the same)
       load-balance : biggest block first, to the task with least load
     default:
       --dist=round-robin

`);

    loadBalanceCmd.main = &main_;
    loadBalanceCmd.description = "Distribute blocks to MPI tasks, always balancing the load.";
    loadBalanceCmd.shortDescription = loadBalanceCmd.description;
    loadBalanceCmd.helpMsg = helpMessage("load-balance", loadBalanceCmd.description, "");
}

string helpMessage(string cmdName, string description, string distHelp)
{
    return format(
`lmr %s --ntasks=<int> [options]

%s

Use this to change the MPI tasks of a simulation that is already prepared,
without repeating the prep-sim stage. For example, on a shared cluster
you can adjust the simulation to suit the number of MPI ranks available.

Run this after 'lmr prep-sim', but it will overwrite use of mpiDistributeBlocks
inside a preparation script. It replaces the file lmrsim/mpimap. The previous map
is saved as lmrsim/mpimap.bak. Then start the simulation with the same number of tasks:

  >  mpirun -np <ntasks>

options ([+] can be repeated):

 -n, --ntasks
     number of MPI tasks. Use the same number with mpirun -np.

%s -p, --preassign
     blocks to fix on a chosen MPI task, as a comma separated list
     of blockId:mpiTask.
     Other blocks are distributed around them.
     example:
       --preassign=0:1,7:0  : block 0 on task 1, and block 7 on task 0

 --sweep
     try a range of task counts and report on the balance for each,
     in the file load-balance-report.txt
     example:
       --sweep=2,16
     Without --ntasks, the mpimap file is left alone.

 -v, --verbose [+]
     Increase verbosity. Lists the load and blocks for each task.

`, cmdName, description, distHelp);
}

int main_(string[] args)
{
    string cmdName = args[1]; // distribute-blocks or load-balance
    int verbosity = 0;
    int nTasks = int.min; // so that we can tell if the user gave a value
    string distStr;
    string preassignStr;
    string sweepStr;
    bool helpWanted = false;
    try {
        helpWanted = getopt(args,
               "v|verbose+", &verbosity,
               "n|ntasks", &nTasks,
               "d|dist", &distStr,
               "p|preassign", &preassignStr,
               "sweep", &sweepStr
               ).helpWanted;
    } catch (Exception e) {
        stderr.writefln("lmr %s: There is something wrong with the command-line arguments/options.", cmdName);
        stderr.writeln(e.msg);
        return 1;
    }
    if (helpWanted) {
        writeln((cmdName == "load-balance") ? loadBalanceCmd.helpMsg : distributeBlocksCmd.helpMsg);
        return 0;
    }
    if (args.length > 2) {
        stderr.writefln("lmr %s: Unexpected argument '%s'.", cmdName, args[2]);
        return 1;
    }

    bool writeMap = (nTasks != int.min);
    bool performSweep = (sweepStr !is null);
    if (!writeMap && !performSweep) {
        stderr.writefln("lmr %s: --ntasks is required, unless only a --sweep is wanted.", cmdName);
        return 1;
    }
    if (writeMap && nTasks < 1) {
        stderr.writefln("lmr %s: --ntasks must be at least 1, got %d.", cmdName, nTasks);
        return 1;
    }
    if (cmdName == "load-balance" && distStr !is null) {
        stderr.writefln("lmr %s: There is no --dist option. Use distribute-blocks to choose the distribution.", cmdName);
        return 1;
    }
    if (distStr is null) distStr = (cmdName == "load-balance") ? "load-balance" : "round-robin";
    bool roundRobin;
    switch (distStr.strip().toLower()) {
    case "load-balance", "loadbalance": roundRobin = false; break;
    case "round-robin", "roundrobin", "uniform": roundRobin = true; break;
    default:
        stderr.writefln("lmr %s: Unknown --dist '%s'. Use load-balance or round-robin.", cmdName, distStr);
        return 1;
    }

    int sweepMin, sweepMax;
    if (performSweep) {
        auto sweepRange = sweepStr.split(",");
        try {
            if (sweepRange.length != 2) throw new Exception("wrong number of values");
            sweepMin = to!int(sweepRange[0].strip());
            sweepMax = to!int(sweepRange[1].strip());
        } catch (Exception e) {
            stderr.writefln("lmr %s: The --sweep range should consist of two integers exactly, min,max. Got '%s'.",
                            cmdName, sweepStr);
            return 1;
        }
        if (sweepMin < 1) {
            stderr.writefln("lmr %s: The --sweep minimum must be at least 1, got %d.", cmdName, sweepMin);
            return 1;
        }
        if (sweepMax <= sweepMin) {
            stderr.writefln("lmr %s: The --sweep range should be given in order min,max. Got '%s'.",
                            cmdName, sweepStr);
            return 1;
        }
    }

    int fewestTasks = min(writeMap ? nTasks : int.max, performSweep ? sweepMin : int.max);
    int[int] preassigned; // MPI task for each preassigned block
    if (preassignStr !is null) {
        foreach (pairStr; preassignStr.split(",")) {
            auto items = pairStr.split(":");
            int blkId, taskId;
            try {
                if (items.length != 2) throw new Exception("wrong number of values");
                blkId = to!int(items[0].strip());
                taskId = to!int(items[1].strip());
            } catch (Exception e) {
                stderr.writefln("lmr %s: Could not parse --preassign item '%s'. Use blockId:mpiTask.",
                                cmdName, pairStr);
                return 1;
            }
            if (blkId in preassigned) {
                stderr.writefln("lmr %s: Block %d appears more than once in --preassign.", cmdName, blkId);
                return 1;
            }
            if (taskId < 0 || taskId >= fewestTasks) {
                stderr.writefln("lmr %s: --preassign puts block %d on task %d, but with %d task(s) the task must be in the range 0 to %d.",
                                cmdName, blkId, taskId, fewestTasks, fewestTasks-1);
                return 1;
            }
            preassigned[blkId] = taskId;
        }
        if (preassigned.length == 0) {
            stderr.writefln("lmr %s: --preassign has no blockId:mpiTask items.", cmdName);
            return 1;
        }
    }

    if (!exists(lmrCfg.cfgFile)) {
        stderr.writefln("lmr %s: Could not find %s. Run 'lmr prep-sim' first.", cmdName, lmrCfg.cfgFile);
        return 1;
    }
    try {
        initConfiguration(); // To read in GlobalConfig and globalBlocks
    } catch (Throwable e) { // Some problems in the config are thrown as Error.
        stderr.writefln("lmr %s: Could not load %s: %s", cmdName, lmrCfg.cfgFile, e.msg);
        return 1;
    }
    if (GlobalConfig.block_marching) {
        stderr.writefln("lmr %s: This simulation uses block marching, so its blocks distribution is handled elsewhere.", cmdName);
        return 1;
    }

    int nFluidBlocks = GlobalConfig.nFluidBlocks;
    int nBlocks = nFluidBlocks + GlobalConfig.nSolidBlocks;
    if (writeMap && nTasks > nFluidBlocks) {
        stderr.writefln("lmr %s: --ntasks=%d is more than the number of fluid blocks, which is %d.",
                        cmdName, nTasks, nFluidBlocks);
        return 1;
    }
    if (performSweep && sweepMax > nFluidBlocks) {
        stderr.writefln("lmr %s: The --sweep maximum, %d, is more than the number of fluid blocks, which is %d.",
                        cmdName, sweepMax, nFluidBlocks);
        return 1;
    }
    foreach (blkId; preassigned.keys.sort) {
        if (blkId < 0 || blkId >= nBlocks) {
            stderr.writefln("lmr %s: Unknown block %d in --preassign. Block ids are in the range 0 to %d.",
                            cmdName, blkId, nBlocks-1);
            return 1;
        }
    }

    // Determine compute load per block.
    // We use the cell count as an estimate of load.
    Tuple!(int,int)[] blockLoads;
    blockLoads.length = nBlocks;
    foreach (iblk, blk; globalBlocks) {
        size_t ncells;
        if (auto fluidblk = cast(FluidBlock) blk) {
            ncells = fluidblk.ncells_expected;
        } else {
            auto solidblk = cast(SSolidBlock) blk;
            assert(solidblk !is null, "Oops, this should be an SSolidBlock object.");
            ncells = solidblk.nicell * solidblk.njcell * solidblk.nkcell;
        }
        blockLoads[iblk] = tuple(to!int(iblk), to!int(ncells));
    }
    if (!roundRobin) {
        // Keep all of the fluid blocks ahead of the solid blocks
        // because every MPI task needs at least one fluid block.
        sort!("a[1] > b[1]", SwapStrategy.stable)(blockLoads[0 .. nFluidBlocks]);
        sort!("a[1] > b[1]", SwapStrategy.stable)(blockLoads[nFluidBlocks .. $]);
    }

    // Do all of the work, with its checks, before writing any file.
    int[] taskLoads;
    int[] mpiTaskList; // For each block, there will be an assigned MPI task.

    auto report = appender!string();
    if (performSweep) {
        report.put("ntasks delta-cell-count packing-quality speedup\n");
        foreach (n; sweepMin .. sweepMax+1) {
            mpiTaskList = mpiDistributeBlocks(n, blockLoads, preassigned, roundRobin, taskLoads);
            if (!everyTaskHasFluidBlock(cmdName, mpiTaskList, n, nFluidBlocks)) return 1;
            auto minLoad = taskLoads.minElement;
            auto maxLoad = taskLoads.maxElement;
            auto deltaCells = maxLoad - minLoad;
            double pq = 1.0 - to!double(maxLoad - minLoad)/maxLoad;
            double speedup = to!double(sum(taskLoads))/maxLoad;
            report.formattedWrite("%03d  %d  %12.6f  %12.6f\n", n, deltaCells, pq, speedup);
        }
    }

    auto mapText = appender!string();
    if (writeMap) {
        mpiTaskList = mpiDistributeBlocks(nTasks, blockLoads, preassigned, roundRobin, taskLoads);
        if (!everyTaskHasFluidBlock(cmdName, mpiTaskList, nTasks, nFluidBlocks)) return 1;
        mapText.put("# indx mpiTask\n");
        foreach (blkId, taskId; mpiTaskList) {
            mapText.formattedWrite("%4d %4d\n", blkId, taskId);
        }
    }

    try {
        if (writeMap) {
            // Have the new map safely on disk before moving the old one.
            string newMapFile = lmrCfg.mpimapFile ~ ".new";
            std.file.write(newMapFile, mapText.data);
            if (exists(lmrCfg.mpimapFile)) rename(lmrCfg.mpimapFile, lmrCfg.mpimapFile ~ ".bak");
            rename(newMapFile, lmrCfg.mpimapFile);
        }
        if (performSweep) {
            std.file.write("load-balance-report.txt", report.data);
        }
    } catch (Exception e) {
        stderr.writefln("lmr %s: Problem writing files: %s", cmdName, e.msg);
        return 1;
    }

    if (writeMap) {
        int totalCells = sum(taskLoads);
        double idealLoad = to!double(totalCells)/nTasks;
        writeln("Load balancing - Distribute blocks to CPUs");
        writefln("Number of processors   \t \t = %d", nTasks);
        writefln("Ideal cell partitioning   \t = %d cells/proc", totalCells/nTasks);
        writefln("Smallest partition factor \t = %.3f", taskLoads.minElement/idealLoad);
        writefln("Largest partition factor  \t = %.3f", taskLoads.maxElement/idealLoad);
        writefln("Largest processor load    \t = %d cells", taskLoads.maxElement);
        if (verbosity > 0) {
            foreach (i, load; taskLoads) {
                auto blkIds = iota(nBlocks).filter!(blkId => mpiTaskList[blkId] == i);
                writefln("task %d: load= %d cells, blocks= %(%d, %)", i, load, blkIds);
            }
        }
    }
    if (performSweep) {
        writeln("Sweep of ntasks written to load-balance-report.txt");
    }
    return 0;
}

/**
 * Assign blocks to MPI tasks, keeping a record of the MPI rank (or task) for every block.
 *
 * This mirrors mpiDistributeBlocks in lua-modules/mpi.lua where possible, so keep the two in step.
 * For load balancing, the caller supplies blockLoads sorted from heaviest load to lightest.
 */
int[] mpiDistributeBlocks(int nTasks, Tuple!(int,int)[] blockLoads,
                          int[int] preassigned, bool roundRobin, ref int[] taskLoads)
{
    // The following list will eventually hold the MPI rank for each block.
    auto mpiTaskList = new int[blockLoads.length];
    mpiTaskList[] = -1;

    // Preassigned blocks.
    foreach (blkId, taskId; preassigned) mpiTaskList[blkId] = taskId;

    // We shall tally the loads, in number of cells, for each MPI task.
    taskLoads.length = nTasks;
    taskLoads[] = 0;
    // Account for the preassigned blocks.
    foreach (bLoad; blockLoads) {
        auto taskId = mpiTaskList[bLoad[0]];
        if (taskId >= 0) taskLoads[taskId] += bLoad[1];
    }

    // Distribute the rest of the blocks.
    if (roundRobin) {
        // For each block, assign to an MPI task, round-robin order.
        int mpirank = 0;
        foreach (bLoad; blockLoads) {
            auto blkId = bLoad[0];
            auto blkLoad = bLoad[1];
            if (mpiTaskList[blkId] < 0) {
                // This block not previously assigned a rank.
                mpiTaskList[blkId] = mpirank;
                taskLoads[mpirank] += blkLoad;
                mpirank = mpirank + 1;
                if (mpirank == nTasks) mpirank = 0;
            }
        }
    } else {
        // Biggest block first into the task with the smallest load.
        foreach (bLoad; blockLoads) {
            auto blkId = bLoad[0];
            auto blkLoad = bLoad[1];
            if (mpiTaskList[blkId] < 0) {
                // Add the so-far-unassigned block to the MPI task with smallest load.
                auto iMin = to!int(taskLoads.minIndex);
                mpiTaskList[blkId] = iMin;
                taskLoads[iMin] += blkLoad;
            }
        }
    }
    return mpiTaskList;
}

/**
 * Check that every MPI task has a fluid block, and complain about the first that does not.
 */
bool everyTaskHasFluidBlock(string cmdName, int[] mpiTaskList, int nTasks, int nFluidBlocks)
{
    foreach (i; 0 .. nTasks) {
        if (!mpiTaskList[0 .. nFluidBlocks].canFind(i)) {
            stderr.writefln("lmr %s: With %d tasks, task %d is left without a fluid block. Change --preassign or use fewer tasks.",
                            cmdName, nTasks, i);
            return false;
        }
    }
    return true;
}
