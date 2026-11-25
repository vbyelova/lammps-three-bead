# script that is used dynamically to analyse output scripts and produce plots.

import numpy as np
import pickle
import re
import os
import subprocess
from collections import defaultdict
import multiprocessing as mp

from modules.parseDump import *
from modules.calcAngles import *
from modules.calcFracDim import * 
from modules.calcPercolation import *
from modules.calcStressTensor import *
from modules.threeBeadClasses import *
from modules.parseRDF import *
from modules.calcPorosity import *
from modules.calcRheology import *
from modules.parallelPercolation import *

# let's get the system data first
unfoldBarriers = [1]#[1, 1, 2, 2, 3, 3, 4, 4, 5, 5]
suffixes = [""]#["", "NOPERCOLATIONNOLJ", "", "NOPERCOLATIONNOLJ", "", "NOPERCOLATIONNOLJ", "", "NOPERCOLATIONNOLJ", "", "NOPERCOLATIONNOLJ"]
refoldBarrier = 2
numRuns = 1

vf = 0.07
numMol = 3939
boxLength = 50
bondsPerAtom = 2
prob = 1

simType = "step strain"
strainFractions = [0.05, 0.1, 0.15, 0.2]
manyStrainParams = (unfoldBarriers, refoldBarrier, numRuns, vf, numMol, boxLength, bondsPerAtom, prob, suffixes, simType, strainFractions)

for barrier, suffix in zip(unfoldBarriers, suffixes):
    for strainFraction in strainFractions:
        prefix = f"stepStrain{strainFraction}_"
        manyRunParams = (unfoldBarriers, refoldBarrier, numRuns, vf, numMol, boxLength, bondsPerAtom, prob, suffixes, simType, strainFraction)
        if bondsPerAtom == 2:
            conditions = f"unfold{barrier}_refold{refoldBarrier}_Vf{vf}_mol{numMol}{suffix}"
        else:
            conditions = f"unfold{barrier}_refold{refoldBarrier}_Vf{vf}_mol{numMol}_bondsPerAtom{bondsPerAtom}{suffix}"
            if prob < 1:
                conditions = f"unfold{barrier}_refold{refoldBarrier}_Vf{vf}_mol{numMol}_bondsPerAtom{bondsPerAtom}_prob{prob}{suffix}"
    
        for runNum in range(numRuns):
            filename = f"Run{runNum}_{conditions}"
            systemData = parseSystemData(f"../mechanics_runs/{conditions}/{filename}/{prefix}output/systemData.txt", simType)
            singleRunParams = (barrier, refoldBarrier, runNum, vf, numMol, boxLength, bondsPerAtom, prob, suffix, simType, strainFraction)

            boxLength, nPar, nSteps, nWrite, equilTime = systemData[0], systemData[1], systemData[2], systemData[3], systemData[4]
            # # let's parse the dump file first and save it for later
            #parseStressAndStrain(*singleRunParams)
            # make directories for data and figures
            if not os.path.exists(f"../mechanics_runs/{conditions}/{filename}/{prefix}analysis/figs"):
                os.makedirs(f"../mechanics_runs/{conditions}/{filename}/{prefix}analysis/figs")
            if not os.path.exists(f"../mechanics_runs/{conditions}/{prefix}averagedFigs"):
                os.makedirs(f"../mechanics_runs/{conditions}/{prefix}averagedFigs")
            if not os.path.exists(f"../mechanics_runs/{conditions}/{prefix}data"):
                os.makedirs(f"../mechanics_runs/{conditions}/{prefix}data")
            if not os.path.exists(f"../mechanics_runs/boxLength{boxLength}"):
                os.makedirs(f"../mechanics_runs/boxLength{boxLength}")
            if not os.path.exists(f"../mechanics_runs/boxLength{boxLength}/vf{vf}"):
                os.makedirs(f"../mechanics_runs/boxLength{boxLength}/vf{vf}")
            if not os.path.exists(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}"):
                os.makedirs(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}")
            if not os.path.exists(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}/prob{prob}"):
                os.makedirs(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}/prob{prob}")
            if not os.path.exists(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}/prob{prob}/{prefix}data"):
                os.makedirs(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}/prob{prob}/{prefix}data")

            # check if particle trajectories have been parsed
            if not os.path.exists(f"../mechanics_runs/{conditions}/{filename}/{prefix}analysis/particleTraj.pkl"):
                data = readData(f"../mechanics_runs/{conditions}/{filename}/{prefix}output/dump.lammpstrj", nSteps, nWrite, nPar, equilTime)
                particles, timesteps = data[0], data[1]
                with open(f"../mechanics_runs/{conditions}/{filename}/{prefix}analysis/particleTraj.pkl", "wb") as f:
                    pickle.dump(particles, f)


                if not os.path.exists(f"../mechanics_runs/{conditions}/{prefix}timesteps.pkl"):
                    with open(f"../mechanics_runs/{conditions}/{prefix}timesteps.pkl", "wb") as f:
                        pickle.dump(timesteps, f)

            if not os.path.exists(f"../mechanics_runs/{conditions}/{filename}/{prefix}analysis/xBounds.pkl"):
                moddedX = readBoxDims(f"../mechanics_runs/{conditions}/{filename}/{prefix}output/dump.lammpstrj")
                with open(f"../mechanics_runs/{conditions}/{filename}/{prefix}analysis/xBounds.pkl", "wb") as f:
                    pickle.dump(moddedX, f)
            # if not os.path.exists(f"../mechanics_runs/{conditions}/{filename}/{prefix}analysis/coordination.pkl"):
            #     coord = coordination(*singleRunParams)
            #     with open(f"../mechanics_runs/{conditions}/{filename}/{prefix}analysis/coordination.pkl", "wb") as f:
            #         pickle.dump(coord, f)

            # check if bonds have been counted yet
            if not os.path.exists(f"../mechanics_runs/{conditions}/{filename}/{prefix}analysis/nBonds.pkl"):
                nBonds = totalBonds(f"../mechanics_runs/{conditions}/{filename}/{prefix}output/nbonds.dat")
                with open(f"../mechanics_runs/{conditions}/{filename}/{prefix}analysis/nBonds.pkl", "wb") as f:
                    pickle.dump(nBonds, f)
            
            # extract bond information e.g. bonded pairs, forces etc
            if not os.path.exists(f"../mechanics_runs/{conditions}/{filename}/{prefix}analysis/bondInfo.pkl"):
                bondInfo = parseBondInfo(*singleRunParams)
                with open(f"../mechanics_runs/{conditions}/{filename}/{prefix}analysis/bondInfo.pkl", "wb") as f:
                    pickle.dump(bondInfo, f)

            # if not os.path.exists(f"../mechanics_runs/{conditions}/{filename}/{prefix}analysis/densityUnfoldedCorr.pkl"):
            #     meanCorr = densityUnfoldedCorrelation(*singleRunParams)
            #     with open(f"../mechanics_runs/{conditions}/{filename}/{prefix}analysis/densityUnfoldedCorr.pkl", "wb") as f:
            #         pickle.dump(meanCorr, f)

            if not os.path.exists(f"../mechanics_runs/{conditions}/{filename}/{prefix}analysis/angleDist.pkl"):
                hist, bins, finalFrameAngles = bimodalAngle(*singleRunParams)
                with open(f"../mechanics_runs/{conditions}/{filename}/{prefix}analysis/angleDist.pkl", "wb") as f:
                    pickle.dump((hist, bins, finalFrameAngles), f)

            if not os.path.exists(f"../mechanics_runs/{conditions}/{filename}/{prefix}analysis/stressAndStrain.pkl"):
                stresses, strains = parseStressAndStrain(*singleRunParams)
                with open(f"../mechanics_runs/{conditions}/{filename}/{prefix}analysis/stressAndStrain.pkl", "wb") as f:
                    pickle.dump((stresses, strains), f)
            # percDims = getPercDims(barrier, refoldBarrier, runNum, vf, numMol, bondsPerAtom, prob, suffix)
            # if not os.path.exists(f"../mechanics_runs/{conditions}/{filename}/{prefix}analysis/percDims.pkl"):
            #     with open(f"../mechanics_runs/{conditions}/{filename}/{prefix}analysis/percDims.pkl", "wb") as f:
            #         pickle.dump(percDims, f)
                
        if not os.path.exists(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}/prob{prob}/{prefix}data/unfoldedOverTime.pkl"):
            avUnfoldOverTime, avUnfoldOverTimeErr = unfoldedOverTime(*manyRunParams)
            with open(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}/prob{prob}/{prefix}data/unfoldedOverTime.pkl", "wb") as f:
                pickle.dump((avUnfoldOverTime, avUnfoldOverTimeErr), f)

        if not os.path.exists(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}/prob{prob}/{prefix}data/avStressAndStrain.pkl"):
            avStresses, avStressesErr, avStrains, avStrainsErr = calcAvStressAndStrain(*manyRunParams)
            with open(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}/prob{prob}/{prefix}data/avStressAndStrain.pkl", "wb") as f:
                pickle.dump((avStresses, avStressesErr, avStrains, avStrainsErr), f)

        if not os.path.exists(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}/prob{prob}/{prefix}data/shearModuli.pkl"):
            avShearModuli, avShearModuliErr = calcAvShearModulus(*manyRunParams)
            with open(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}/prob{prob}/{prefix}data/shearModuli.pkl", "wb") as f:
                pickle.dump((avShearModuli, avShearModuliErr), f)
                
            
# if not os.path.exists(f"../mechanics_runs/boxLengtsh{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}/prob{prob}/{prefix}data/atPercFractalDims.pkl"):
#     atPercFinalFractalDims, atPercFinalFractalDimsError, atPercCorrLength, atPercCorrLengthErr = (
#                                                                             findAllFractalDims(unfoldBarriers, refoldBarrier,
#                                                                             numRuns, vf, numMol, boxLength,
#                                                                             True, bondsPerAtom, prob, suffixes))
#     with open(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}/prob{prob}/{prefix}data/atPercFractalDims.pkl", "wb") as f:
#          pickle.dump((atPercFinalFractalDims, atPercFinalFractalDimsError, atPercCorrLength, atPercCorrLengthErr), f)

#     simEndFinalFractalDims, simEndFinalFractalDimsError, simEndCorrLength, simEndCorrLengthErr = (
#                                                                             findAllFractalDims(unfoldBarriers, refoldBarrier,
#                                                                             numRuns, vf, numMol, boxLength,
#                                                                             False, bondsPerAtom, prob, suffixes))
#     with open(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}/prob{prob}/{prefix}data/simEndFractalDims.pkl", "wb") as f:
#          pickle.dump((simEndFinalFractalDims, simEndFinalFractalDimsError, simEndCorrLength, simEndCorrLengthErr), f)

# if not os.path.exists(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}/prob{prob}/{prefix}data/avPercolation.pkl"):
#     avPercolation, avPercolationErr = calcAvPercolation(*manyRunParams)
#     with open(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}/prob{prob}/{prefix}data/avPercolation.pkl", "wb") as f:
#             pickle.dump((avPercolation, avPercolationErr), f)

# perc_args = [
#     (singleRunParams)
#     for barrier, suffix in zip(unfoldBarriers, suffixes)
#     for runNum in range(numRuns)
#     if suffix not in ("NOPERCOLATIONNOLJ", "NOPERCOLATION")   # skip non-percolation runs early
# ]

# # Use all available cores, or cap it (e.g. mp.cpu_count() - 1)
# with mp.Pool(processes=mp.cpu_count()) as pool:
#     pool.map(process_single_run, perc_args)

# if not os.path.exists(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}/prob{prob}/{prefix}data/avRDF.pkl"):
#     avRDFs, avRDFsErr, shellBounds = calcPosRDF(*manyRunParams)
#     with open(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}/prob{prob}/{prefix}data/avRDF.pkl", "wb") as f:
#         pickle.dump((avRDFs, avRDFsErr, shellBounds), f)
#     plotAvRDF(*manyRunParams)

# if not os.path.exists(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}/prob{prob}/{prefix}data/avNewUnfoldedMol.pkl"):
#     avNewUnfoldedMol, avNewUnfoldedMolErr = avUnfoldPerFrame(*manyRunParams)
#     with open(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}/prob{prob}/{prefix}data/avNewUnfoldedMol.pkl", "wb") as f:
#         pickle.dump((avNewUnfoldedMol, avNewUnfoldedMolErr), f)


# if not os.path.exists(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/{prefix}data/avPressure.pkl"):
#     avPressure, avPressureErr = calcAvPressure(*manyRunParams)
#     with open(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/{prefix}data/avPressure.pkl", "wb") as f:
#         pickle.dump((avPressure, avPressureErr), f)

# if not os.path.exists(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}/prob{prob}/{prefix}data/avCoordination.pkl"):
#     avCoordination, avCoordinationErr = plotAvCoordination(*manyRunParams)
#     with open(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}/prob{prob}/{prefix}data/avCoordination.pkl", "wb") as f:
#         pickle.dump((avCoordination, avCoordinationErr), f)
plotShearModuli(*manyStrainParams)
# if not os.path.exists(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}/prob{prob}/{prefix}data/shearModuli.pkl"):
#     shearModuli, shearModuliErr = calcAvShearModulus(*manyRunParams)
#     with open(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}/prob{prob}/{prefix}data/shearModuli.pkl", "wb") as f:
#         pickle.dump((shearModuli, shearModuliErr), f)

#plotAvBimodalAngle(*manyRunParams)
# avAllCounts, avAllCountsErr, avAllMeanAngles, avAllMeanAnglesErr, avCorrFuncs, avCorrFuncsErr = calcAvDensityUnfoldedCorr(*manyRunParams)
# with open(f"../mechanics_runs/boxLength{boxLength}/vf{vf}/bondsPerAtom{bondsPerAtom}/prob{prob}/{prefix}data/densityUnfoldedCorr.pkl", "wb") as f:
#    pickle.dump((avAllCounts, avAllCountsErr, avAllMeanAngles, avAllMeanAnglesErr, avCorrFuncs, avCorrFuncsErr), f)
#plotAvDensityUnfoldedCorr(*manyRunParams)
#plotAverageFractalDim(*manyRunParams)
#plotTogetherShifted(unfoldBarriers, refoldBarrier, numRuns, numMol, vf, boxLength)
#plotTogether(unfoldBarriers, refoldBarrier, numRuns, numMol ,vf, boxLength)
#anglePopulation(*manyRunParams)
#plotAvCoordination(*manyRunParams)
#plotCrosslinkPercentAtPercAndSimEnd(*manyRunParams)
#plotBimodalAndDensityUnfoldedCorr(*manyRunParams)
#plotUnfoldedOverTimeStepStrain(*manyRunParams)

#plotShearModuli(*manyRunParams)
#plotAvPercolation(unfoldBarriers, refoldBarrier, numRuns, vf, numMol, boxLength, suffixes)
#plotTotalInterMol(unfoldBarriers, refoldBarrier, numRuns, numMol, vf, boxLength, bondsPerAtom)
#plotAvPressure(*manyRunParams)
#plotFolded(*manyRunParams)
#plotTwoVfFractalDim(unfoldBarriers, refoldBarrier, numRuns, [0.07, 0.07], [31512, 3939], [100, 50], bondsPerAtom, prob)
#plotCentralCoordination(*manyRunParams)

print("done :D")
