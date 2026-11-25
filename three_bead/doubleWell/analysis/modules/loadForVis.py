import pymol
import os
import pickle
import subprocess
from pymol import cgo, cmd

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

    dark_grey = (0.155, 0.117, 0.412)
    pink = (1, 0, 0.33)

    r = dark_grey[0] + norm * (pink[0] - dark_grey[0])
    g = dark_grey[1] + norm * (pink[1] - dark_grey[1])
    b = dark_grey[2] + norm * (pink[2] - dark_grey[2])
    return r, g, b

def forceToTransparency(force, minForce, maxForce):
    norm = (force - minForce) / (maxForce - minForce)
    return norm

def loadForceVis(barrier, refoldBarrier, runNum ,vf, numMol, boxLength, particles, unfoldedMols, angles, bondsPerAtom, prob, suffix, simType, strainFraction):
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
    minAngle = min(min(angles.values()))
    maxAngle = max(max(angles.values()))
    print(minAngle, maxAngle)
    for frame in range(frames):
        frame_cgo = []
        
        for num, p in enumerate(particles):
            x = particles[num].properties[frame, 1]
            y = particles[num].properties[frame, 2]
            z = particles[num].properties[frame, 3]
            molID = int(particles[num].properties[frame, 5])
            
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
        cmd.load_cgo(frame_cgo, f"angle_unfold{barrier}_Run{runNum}_Vf{vf}_mol{numMol}", state = frame + 1)

    cmd.zoom("all", buffer = 5)
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    # framesDir = os.path.abspath("./frames")
    # saveMovie(vf, numMol, runNum, timesteps)
    # framesToMp4(f"Run{runNum}_Vf{vf}_mol{numMol}.mp4", framesDir, fps = 10)
    return

def sparklyNewPeriodicCylinder(x1, y1, z1, x2, y2, z2, boxLength, moddedX, frame):
    r1 = np.array([x1, y1, z1])
    r2 = np.array([x2, y2, z2])
    dr = r2 - r1

    part1, part2 = r1, r1
    part3, part4 = r2, r2
    # find closest boundary
    for dim in range(1, 3):
        if dr[dim] > 0.5 * boxLength:
            boundary = 0.5 * boxLength
            part2[dim] = boundary
        if dr[dim] < - 0.5 * boxLength:
            boundary = -0.5 * boxLength
            part4[dim] = boundary

    dx = moddedX[frame][1] - boxLength
    if dr[0] > 0.5 * boxLength + dx:
        boundary = 0.5 * boxLength + dx
        part2[dim] = boundary
    if dr[0] < - 0.5 * boxLength:
        boundary = -0.5 * boxLength
        part4[dim] = boundary

    return part1, part2, part3, part4

def periodicCylinder(x1, y1, z1, x2, y2, z2, boxLength, moddedX, frame):
    """A function that takes in a bond that crosses a periodic boundary and draws it as two
        separate cylinders."""

    # this is how much the x axis boundary extends with step strain in +ve direction
    dx = moddedX[frame][1] - boxLength
    
    r1 = np.array([x1, y1, z1])
    r2 = np.array([x2, y2, z2])
    dr = r2 - r1
    dr -= boxLength * np.round(dr / boxLength)
    cylinderEnd = r1 + dr
    intersectFracs = [0, 1]

    # check which dimension has overlapping bond
    for dim in range(3):
        if dr[dim] == 0:
            continue
        if dr[dim] > 0:
            boundary = 0.5 * boxLength
        else:
            boundary = -0.5 * boxLength
        # get where the bond crosses the boundary as a fraction of bond length
        intersectsAt = (boundary - r1[dim]) / dr[dim]
        if 0 < intersectsAt < 1:
            intersectFracs.append(intersectsAt)
    intersectFracs = sorted(set(intersectFracs))
    cylinderParts = []
    for i in range(len(intersectFracs) - 1):
        part1 = r1 + intersectFracs[i] * dr
        part2 = r1 + intersectFracs[i + 1] * dr
        
        middle = (part1 + part2) / 2
        part1 -= boxLength * np.floor((middle + 0.5 * boxLength) / boxLength)
        part2 -= boxLength * np.floor((middle + 0.5 * boxLength) / boxLength)

        for part in part1, part2:
        #    if part[0] doesn't fit in the original boxlength
            if part[0] >= 0.5 * boxLength:
        #        get height of particle as a fraction of box size
                yRatio = (part[1] + 0.5 * boxLength) / boxLength
                part[0] += dx * (1.0 - yRatio)
        #        add dx - (dx * fraction of part[1] / boxlength) to part[0] in positive part[0]       


        cylinderParts.append((part1, part2))
    return cylinderParts

def loadBondForceVis(barrier, refoldBarrier, runNum ,vf, numMol, boxLength, particles, bondsPerAtom, prob, suffix, simType, strainFraction):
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
        
    filename = f"Run{runNum}_{conditions}"
    with open(f"../mechanics_runs/{conditions}/{prefix}timesteps.pkl", "rb") as f:
        timesteps = pickle.load(f)
    frames = len(timesteps)
    with open(f"../mechanics_runs/{conditions}/{filename}/{prefix}analysis/bondInfo.pkl", "rb") as f:
        bondInfo = pickle.load(f)
    with open(f"../mechanics_runs/{conditions}/{filename}/{prefix}analysis/xBounds.pkl", "rb") as f:
        moddedX = pickle.load(f)
    allBonds = np.vstack(list(bondInfo.values()))
    mags = np.linalg.norm(allBonds[:, 3:6], axis=1)
    minForce, maxForce = mags.min(), mags.max()
    
    for frame in range(frames):
        counter = 0
        frame_cgo = []
        bonds = bondInfo[frame]
        for b in range(len(bonds)):
            bond = bonds[b]
            atom1index = int(bond[1]) - 1
            atom2index = int(bond[2]) - 1
            largestBondForce = np.linalg.norm(bond[3:6])
            forceColour = forceToColour(largestBondForce, minForce, maxForce)
            colour = 0 ,1 ,0
            x1 = particles[atom1index].properties[frame, 1]
            y1 = particles[atom1index].properties[frame, 2]
            z1 = particles[atom1index].properties[frame, 3]

            x2 = particles[atom2index].properties[frame, 1]
            y2 = particles[atom2index].properties[frame, 2]
            z2 = particles[atom2index].properties[frame, 3]            
            # if 10 < z < 25:

            if (x1-x2)**2 >= (0.5 * boxLength)**2 or (y1-y2)**2 >= (0.5 * boxLength)**2 or(z1-z2)**2 >= (0.5 * boxLength)**2:
                part1, part2, part3, part4 = sparklyNewPeriodicCylinder(x1, y1, z1, x2, y2, z2, boxLength, moddedX, frame)
                counter += 1

                frame_cgo.extend([cgo.ALPHA, val, cgo.CYLINDER, *part1, *part2, 0.5, *forceColour, *forceColour])
                frame_cgo.extend([cgo.ALPHA, val, cgo.CYLINDER, *part3, *part4, 0.5, *forceColour, *forceColour])
            if (x1-x2)**2 < (0.5 * boxLength)**2 and (y1-y2)**2 < (0.5 * boxLength)**2 and (z1-z2)**2 < (0.5 * boxLength)**2:
                val = forceToTransparency(largestBondForce, minForce, maxForce)
                cylinder = [cgo.ALPHA, val, cgo.CYLINDER, x1, y1, z1, x2, y2, z2, 0.5, *forceColour, *forceColour]
                frame_cgo.extend(cylinder)
                counter += 1
        # for pore in pores:
        #     x, y, z = pore["pos"]
        #     poreRadius = pore["size"]

        #     r, g, b = 0, 0.5, 0
        #     frame_cgo.extend([cgo.COLOR, r, g, b, cgo.SPHERE, x, y, z, poreRadius])
        cmd.load_cgo(frame_cgo, f"angle_unfold{barrier}_Run{runNum}_Vf{vf}_mol{numMol}", state = frame + 1)
        # print(counter)

    cmd.zoom("all", buffer = 5)
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.set("transparency", 0.6)
    return

def loadCoordVis(barrier, refoldBarrier, runNum, vf, numMol, particles, timesteps, parCoordination):
    """visualises trajectories in pymol and colours according to extent of molecule coordination."""
    pymol.finish_launching()
    
    parRadius = 2 ** (1/6) * 0.4
    
    for frame in range(len(timesteps)):
        frame_cgo = []
        
        for num, p in enumerate(particles):
            x = particles[num].properties[frame, 1]
            y = particles[num].properties[frame, 2]
            z = particles[num].properties[frame, 3]
            molID = int(particles[num].properties[frame, 5])
            
            if molID < len(parCoordination[frame]):
                coord = parCoordination[frame][molID]
        
            r, g, b = coordToColour(coord)
            
            frame_cgo.extend([cgo.COLOR, r, g, b, cgo.SPHERE, x, y, z, parRadius])

        cmd.load_cgo(frame_cgo, f"coordination_unfold{barrier}_Run{runNum}_Vf{vf}_mol{numMol}", state = frame + 1)
        
    cmd.zoom("all", buffer = 5)
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    # framesDir = os.path.abspath("./frames")
    # saveMovie(vf, numMol, runNum, timesteps)
    # framesToMp4(f"Run{runNum}_Vf{vf}_mol{numMol}.mp4", framesDir, fps = 10)
    return
