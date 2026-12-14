import pymol
import os
import pickle
import subprocess
from pymol import cgo, cmd
from pymol.cgo import *
from .calcPorosity import *

def angleToColour(angle, minAngle, maxAngle):
    """returns normalised values for a spectrum of blue to red"""
    norm = (angle - minAngle) / (maxAngle - minAngle)
    norm = max(0, min(1, norm))
    r = norm
    g = 0
    b = 1 - norm
    return r, g, b

def coordToColour(coordNum, minCoord = 0, maxCoord = 2):
    """returns normalised values for a spectrum of"""
    norm = (coordNum - minCoord) / (maxCoord - minCoord)
    norm = max(0, min(1, norm))
    r = 0
    g = norm
    b = 1- norm
    return r, g, b

def forceToColour(force, minForce, maxForce):
    norm = (force - minForce) / (maxForce - minForce)
    norm = max(0.0, min(1.0, norm))
    norm = norm * norm * (3 - norm)
    dark_grey = (0.9098, 0.9098, 0.9098)
    pink = (1, 0, 0)

    r = dark_grey[0] + norm * (pink[0] - dark_grey[0])
    g = dark_grey[1] + norm * (pink[1] - dark_grey[1])
    b = dark_grey[2] + norm * (pink[2] - dark_grey[2])
    return r, g, b

def forceNormal(force, minForce, maxForce):
    norm = (force - minForce) / (maxForce - minForce)
    return norm

def loadForceVis(barrier, refoldBarrier, runNum ,vf, numMol, boxLength, particles, unfoldedMols, angles, bondsPerAtom, prob, suffix, simType, strainFraction, xy):
    """visualises trajectories over time according to unfolding degree of molecule."""
    if simType == "step strain":
        prefix = f"stepStrain{strainFraction}_"
    elif simType == "gelation":
        prefix = ""
    pymol.finish_launching()
    # runNum = 10
    parRadius = 2 ** (1/6) * 0.4
    if bondsPerAtom == 2:
        conditions = f"unfold{barrier}_refold{refoldBarrier}_Vf{vf}_mol{numMol}{suffix}"
    else:
        conditions = f"unfold{barrier}_refold{refoldBarrier}_Vf{vf}_mol{numMol}_bondsPerAtom{bondsPerAtom}{suffix}"
    if prob < 1:
        conditions = f"unfold{barrier}_refold{refoldBarrier}_Vf{vf}_mol{numMol}_bondsPerAtom{bondsPerAtom}_prob{prob}{suffix}"
        
    filename = f"Run{runNum}_{conditions}"
    with open(f"../mechanics_runs/{conditions}/{prefix}timesteps.pkl", "rb") as f:
        timesteps = pickle.load(f)
    #pores = calcPorosity(barrier, refoldBarrier, runNum, vf, numMol, boxLength)
    frames = len(timesteps)
    allAngles = np.array([theta for frame in angles.values() for theta in frame.values()])
    minAngle, maxAngle = allAngles.min(), allAngles.max()
    for frame in range(frames):
        frame_cgo = []
        
        for num, p in enumerate(particles):
            x = particles[num].properties[frame, 1]
            y = particles[num].properties[frame, 2]
            z = particles[num].properties[frame, 3]
            molID = int(particles[num].properties[frame, 5]) - 1

            lx = xy[frame]
            yRatio = (y + 0.5*boxLength) / boxLength
            x -= yRatio * lx

            if x >= 0.5 * boxLength:
                print(x)
            # if x <= 0.5 * -boxLength:
            #     x += boxLength

            if molID < len(angles[frame]):
                angle = angles[frame][molID]
        
            r, g, b = angleToColour(angle, minAngle, maxAngle)
            
            # if 10 < z < 25:
            frame_cgo.extend([cgo.COLOR, r, g, b, cgo.SPHERE, x, y, z, parRadius])
        # for pore in pores:
        #     x, y, z = pore["pos"]
        #     poreRadius = pore["size"]

        #     r, g, b = 0, 0.5, 0
        #     frame_cgo.extend([cgo.COLOR, r, g, b, cgo.SPHERE, x, y, z, poreRadius])
        cmd.load_cgo(frame_cgo, f"angle_unfold{barrier}_Run{runNum}_Vf{vf}_mol{numMol}parz", state = frame + 1)

    cmd.zoom("all", buffer = 5)
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    # framesDir = os.path.abspath("./frames")
    # saveMovie(vf, numMol, runNum, timesteps)
    # framesToMp4(f"Run{runNum}_Vf{vf}_mol{numMol}.mp4", framesDir, fps = 10)
    return



def loadBondForceVis(barrier, refoldBarrier, runNum ,vf, numMol, boxLength, particles, unfoldedMols, angles, bondsPerAtom, prob, suffix, simType, strainFraction):
    """loads in bond information and visualises them as cylinders"""
    if simType == "step strain":
        prefix = f"stepStrain{strainFraction}_"
    elif simType == "gelation":
        prefix = ""
    pymol.finish_launching()
    parRadius = 2 ** (1/6) * 0.4
    if bondsPerAtom == 2:
        conditions = f"unfold{barrier}_refold{refoldBarrier}_Vf{vf}_mol{numMol}{suffix}"
    else:
        conditions = f"unfold{barrier}_refold{refoldBarrier}_Vf{vf}_mol{numMol}_bondsPerAtom{bondsPerAtom}{suffix}"
    if prob < 1:
        conditions = f"unfold{barrier}_refold{refoldBarrier}_Vf{vf}_mol{numMol}_bondsPerAtom{bondsPerAtom}_prob{prob}{suffix}"
    allAngles = np.array([theta for frame in angles.values() for theta in frame.values()])
    minAngle, maxAngle = allAngles.min(), allAngles.max()
    filename = f"Run{runNum}_{conditions}"
    with open(f"../mechanics_runs/{conditions}/{prefix}timesteps.pkl", "rb") as f:
        timesteps = pickle.load(f)
    
    with open(f"../mechanics_runs/{conditions}/{filename}/{prefix}analysis/bondInfo.pkl", "rb") as f:
        bondInfo = pickle.load(f)
    with open(f"../mechanics_runs/{conditions}/{filename}/{prefix}analysis/xBounds.pkl", "rb") as f:
        moddedX = pickle.load(f)
    frames = len(bondInfo)
    allBonds = np.vstack(list(bondInfo.values()))
    mags = np.linalg.norm(allBonds[:, 3:6], axis=1)
    minForce, maxForce = mags.min(), mags.max()
    
    for frame in range(frames):
        counter = 0
        frame_cgo = []
        bonds = bondInfo[frame]
        for num in range(len(bonds)):
            bond = bonds[num]
            atom1index = int(bond[1]) - 1
            atom2index = int(bond[2]) - 1
            largestBondForce = np.linalg.norm(bond[3:6])
            x1 = particles[atom1index].properties[frame, 1]
            y1 = particles[atom1index].properties[frame, 2]
            z1 = particles[atom1index].properties[frame, 3]
            molID1 = int(particles[atom1index].properties[frame, 5]) - 1
            molID2 = int(particles[atom2index].properties[frame, 5]) - 1      
            if molID1 == molID2:
                angle = angles[frame][molID1]
                r, g, b = angleToColour(angle, minAngle, maxAngle)
                
            if molID1 != molID2:
                r = 1
                g = 0.765
                b = 0


            x2 = particles[atom2index].properties[frame, 1]
            y2 = particles[atom2index].properties[frame, 2]
            z2 = particles[atom2index].properties[frame, 3]            
            # if 10 < z < 25:
            val = forceNormal(largestBondForce, minForce, maxForce)

            r1 = np.array([x1, y1, z1])
            r2 = np.array([x2, y2, z2])
            dr = r2 - r1
            
            lx = moddedX[frame][1]
            box = np.array([lx, boxLength, boxLength])

            if np.any(np.abs(dr) >= 0.5 * box):                continue
                # cylinderParts = periodicCylinder(x1, y1, z1, x2, y2, z2, boxLength, moddedX, frame)
                # for part1, part2 in cylinderParts:
                #     frame_cgo.extend([cgo.ALPHA, val, cgo.CYLINDER, *part1, *part2, 0.5, 0, 1, 0.5, *forceColour])
            else:
                frame_cgo.extend([cgo.CYLINDER, *r1, *r2, val, r, g, b, r, g, b])

        cmd.load_cgo(frame_cgo, f"angle_unfold{barrier}_Run{runNum}_Vf{vf}_mol{numMol}", state = frame + 1)
    cmd.zoom("all", buffer = 5)
    cmd.bg_color("white")
    cmd.set("transparency_mode", 2)
    cmd.set("ray_opaque_background", 1)
    return
