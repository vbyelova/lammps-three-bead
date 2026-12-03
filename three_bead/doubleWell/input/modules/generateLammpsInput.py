# code to generate input files for lammps.

import numpy as np
from numpy import random
from random import randint

def generateLammpsInput(conditions, filename, boxLength, numMol, prob, bondsPerAtom):
    """file to set variables and write out lammps input file for gelation and network growth simulation."""
    Nsteps = 700000 
    equilTime = 120000
    r_cutoff = 1.112462048
    seed = randint(100000, 999999)
    comm = 10
    numPar = numMol * 3
    tstep = 0.001
    halfLength = int(0.5 * boxLength)

    print("writing input file..")
    # write system parameters to file
    with open(f"../mechanics_runs/{conditions}/{filename}/output/systemData.txt", "w") as f:
        f.write(f"[systemData]\n")
        f.write(f"boxLength = {boxLength}\n")
        f.write(f"Npar = {numPar}\n")
        f.write(f"Nsteps = {Nsteps}\n")
        f.write("Nwrite = 1000\n")
        f.write(f"equilTime = {equilTime}\n")
        f.write(f"prob = {prob}\n")

    # actually write the lammps input file now
    with open(f"../mechanics_runs/{conditions}/{filename}/input/in.lammps", "w") as f:
        # set some simulation variables
        f.write(f"# simulation variables\n\n")
        f.write(f"variable Nsteps         equal {Nsteps}\n")
        f.write(f"variable Nwrite         equal 1000\n")
        f.write(f"variable equilTime      equal {equilTime}\n")
        f.write(f"variable seed           equal {seed}\n")
        f.write(f"variable tstep          equal {tstep}\n")
        f.write(f"variable boxLength      equal lx\n")
        f.write(f"variable r_cutoff       equal {r_cutoff}\n")
        f.write(f"variable s              equal logfreq3(10,100,{Nsteps})\n")
        f.write(f"variable prob           equal {prob}\n\n")

        # now some configuration stuff
        f.write(f"# configure simulation\n\n")
        f.write(f"units lj\n")
        f.write(f"boundary p p p\n")
        f.write(f"atom_style angle\n\n")
        f.write(f"read_data {filename}.in"
                f" extra/bond/per/atom {bondsPerAtom} extra/special/per/atom {bondsPerAtom}00\n")
        f.write(f"log input_log.lammps\n")
        f.write("min_style fire\n\n")

        # print thermodynamic info
        f.write(f"thermo 1000\n")

        # equilibration stuff
        f.write(f"# equilibration parameters\n\n")
        f.write(f"bond_style harmonic\n")
        f.write(f"bond_coeff 1 3 {r_cutoff} #intramolecular\n")
        f.write(f"bond_coeff 2 3 {r_cutoff} #intermolecular\n\n")
        f.write(f"fix nvelim all nve/limit 1.0\n")
        f.write(f"fix thermoequil all langevin 1 1 10 {seed}\n\n")
        f.write(f"angle_style harmonic\n")
        f.write(f"angle_coeff 1 1000 60\n")
        f.write(f"comm_modify cutoff {comm}\n\n")
        f.write(f"pair_style soft {r_cutoff}\n")
        f.write(f"pair_coeff * * 10\n\n")

        f.write(f"minimize 1.0e-4 1.0e-6 1000 10000\n")
        f.write(f"velocity all create 1 {seed} mom yes rot yes dist gaussian\n\n")

        # f.write(f"dump 1 all custom 1000 ../output/dump.lammpstrj"
        #         f" id x y z type mol\n")
        # f.write(f"dump_modify 1 sort id\n\n")

        f.write(f"timestep 0.0001\n\n")

        f.write(f"run {equilTime}\n")
        f.write(f"unfix nvelim\n")
        f.write(f"unfix thermoequil\n\n")

        f.write(f"fix pressequil all npt temp 1 1 10 iso 1 1 10\n")
        f.write(f"run {equilTime}\n")
        f.write(f"unfix pressequil\n\n")

        # now defining main simulation parameters
        f.write(f"# main simulation parameters\n\n")
        f.write(f"pair_style hybrid/overlay zero 5 lj/cut {r_cutoff}\n")
        f.write(f"pair_coeff * * lj/cut 1.0 1.0\n")
        f.write(f"pair_coeff * * zero 5\n")
        f.write(f"pair_modify shift yes\n\n")

        f.write(f"include ../../angleInfo.in\n")
        # f.write(f"compute angles all angle/local theta\n")
        # f.write(f"compute angle_pe all angle/local eng\n\n")

        f.write(f"fix bd_nve all nve\n")
        f.write(f"fix bd_langevin all langevin 1 1 10 {seed}\n")
        f.write(f"fix percolate all bond/create 1 1 1 {r_cutoff} 2 iparam {bondsPerAtom}"
                f" 1 jparam {bondsPerAtom} 1 molecule inter prob {prob} {seed}\n\n")
        
        # a bunch of computes
        # f.write(f"# compute commands for analysis\n\n")
        # f.write(f"compute intra all nbond/atom bond/type 1\n")
        # f.write(f"compute inter all nbond/atom bond/type 2\n")
        # f.write(f"compute totalbonds all count/type bond\n")
        # f.write(f"variable totalintra equal c_totalbonds[1]\n")
        # f.write(f"variable totalinter equal c_totalbonds[2]\n")
        # f.write(f"variable allbonds equal v_totalintra+v_totalinter\n\n")

        # f.write(f"compute bondedatomid1 all property/local batom1\n")
        # f.write(f"compute bondedatomid2 all property/local batom2\n")
        # f.write(f"compute btype all property/local btype\n")
        # f.write(f"compute bondforce all bond/local fx fy fz\n")
        # f.write(f"compute bonddir all bond/local dx dy dz\n")
        # f.write(f"compute bondlen all bond/local dist\n")
        # f.write(f"variable vol equal lx*ly*lz\n\n")

        # more dumps

        # f.write(f"# dump commands\n\n")
        # f.write(f"undump 1\n")
        # f.write(f"reset_timestep 0\n")
        # f.write(f"dump 1 all custom 1000 ../output/dump.lammpstrj"
        #         f" id x y z type mol\n")
        # f.write(f"dump_modify 1 sort id\n")
        # f.write(f"dump_modify 1 every v_s\n\n")

        # f.write(f"compute myrdf all rdf {halfLength} 1 1\n")
        # f.write(f"fix rdfstuff all ave/time 1000 1 1000 c_myrdf[*] "
        #         f"file ../output/rdf.dat mode vector\n\n")

        # f.write(f'fix nbondsfile all print v_s "${{allbonds}} " file'
        #         f' ../output/nbonds.dat screen no\n')
        # f.write(f"dump bondinfo all local 1000 ../output/bondinfo.dat"
        #         f" index c_bondedatomid1 c_bondedatomid2"
        #         f" c_bondforce[*] c_bonddir[*] c_bondlen\n")

        # f.write(f"dump angles all local 1000 ../output/moleculeangles.dat"
        #         f" index c_angles c_angle_pe\n\n")
        
        # f.write(f"dump_modify bondinfo every v_s\n\n")
        # f.write(f"dump_modify angles every v_s\n\n")


        # let's run the main sim
        f.write(f"# main simulation\n\n")
        f.write(f"timestep {tstep}\n")
        f.write(f"neighbor 0.5 bin\n")
        f.write(f"neigh_modify every 1 delay 2 check yes\n")
        f.write(f"run {Nsteps}\n")

        f.write(f"write_restart restart.gel")

    print(f"file written to ../mechanics_runs/{conditions}/{filename}")

def prestructure(conditions, filename, boxLength, prob, bondsPerAtom):
    """writes lammps input file for simulations with variable equilibration conditions.
        Requirements:
                - equilibration LJ / square well variable 
                - gelation LJ as truncated repulsive (represents lamp switch on)
                - V_f as 7%
                - inclusion of unfolding as that's very nice for dimer monomerization"""

def stepStrainInput(conditions, filename, boxLength, numMol, prob, bondsPerAtom, strainFraction):
    """writes lammps input file for step strain simulations, runs based on restart file. """
    Nsteps =  50000
    Nwrite = 5000
    r_cutoff = 1.112462048
    seed = randint(100000, 999999)
    comm = 10
    numPar = numMol * 3
    tstep = 0.001
    halfLength = int(0.5 * boxLength)

    print("writing input file..")
    prefix = f"stepStrain{strainFraction}_"
    with open(f"../mechanics_runs/{conditions}/{filename}/{prefix}output/systemData.txt", "w") as f:
        f.write(f"[systemData]\n")
        f.write(f"boxLength = {boxLength}\n")
        f.write(f"Npar = {numPar}\n")
        f.write(f"Nsteps = {Nsteps}\n")
        f.write(f"Nwrite = {Nwrite}\n")
        f.write(f"equilTime = 0\n")
        f.write(f"prob = {prob}\n")

    # actually write the lammps input file now
    with open(f"../mechanics_runs/{conditions}/{filename}/input/stepStrain{strainFraction}_in.lammps", "w") as f:
        # set some simulation variables
        f.write(f"# simulation variables\n\n")
        f.write(f"variable Nsteps         equal {Nsteps * 3.04 + 5000}\n")
        f.write(f"variable Nwrite         equal {Nwrite}\n")
        f.write(f"variable seed           equal {seed}\n")
        f.write(f"variable boxLength      equal lx\n")
        f.write(f"variable r_cutoff       equal {r_cutoff}\n")
        f.write(f"variable prob           equal {prob}\n\n")
        f.write(f"variable s              equal logfreq3(1,50,{Nsteps * 3.04 + 5000})\n")
        # now some configuration stuff
        f.write(f"# configure simulation\n\n")
        f.write(f"boundary p p p\n")
        f.write(f"read_restart restart.gel\n")
        f.write(f"change_box all triclinic\n")
        f.write(f"log stepstrain{strainFraction}_input_log.lammps\n")

        # output thermo info
        f.write(f"thermo 1000\n\n")

        # add pair coefficietns
        f.write(f"pair_style hybrid/overlay zero 5 lj/cut 1.112462048\n")
        f.write(f"pair_coeff * * lj/cut 1.0 1.0\n")
        f.write(f"pair_coeff * * zero 5\n")
        f.write(f"pair_modify shift yes\n\n")

        # add unfolding and percolation, output dump file
        f.write(f"include ../../angleInfo.in\n")
        f.write(f"fix bd_nve all nve\n")
        f.write(f"fix bd_langevin all langevin 1 1 10 {seed}\n")
        f.write(f"fix percolate all bond/create 1 1 1 {r_cutoff} 2 iparam {bondsPerAtom}"
                f" 1 jparam {bondsPerAtom} 1 molecule inter prob {prob} {seed}\n\n")
        f.write(f"dump 1 all custom {Nwrite} ../stepStrain{strainFraction}_output/dump.lammpstrj"
                f" id x y z type mol\n\n")

        # reset image flags for triclinic system
        f.write(f"# reneighbour and reset image flags after box change\n")
        f.write(f"reset_atoms image all\n")
        f.write(f"reset_timestep 0\n\n")

        # output stress and change in box tilt
        f.write(f"# calculate global scalar stress and strain\n")
        f.write(f"variable xy equal xy\n")
        f.write(f"compute individualstress all stress/atom NULL\n")
        f.write(f"compute stress all reduce sum c_individualstress[1] c_individualstress[2] c_individualstress[3]\n\n")

        f.write(f"variable s1 equal c_stress[1]\n")
        f.write(f"variable s2 equal c_stress[2]\n")
        f.write(f"variable s3 equal c_stress[3]\n")

        f.write(f'fix stressoutput all print v_s "$(step) ${{s1}} ${{s2}} ${{s3}} ${{xy}}" '
                f'file ../stepStrain{strainFraction}_output/stress.dat screen no title "# step sxx syy szz xy"\n\n')

        # output intramolecular angles and bond info

        f.write(f"# compute commands for analysis\n\n")
        f.write(f"compute intra all nbond/atom bond/type 1\n")
        f.write(f"compute inter all nbond/atom bond/type 2\n")
        f.write(f"compute totalbonds all count/type bond\n")
        f.write(f"variable totalintra equal c_totalbonds[1]\n")
        f.write(f"variable totalinter equal c_totalbonds[2]\n")
        f.write(f"variable allbonds equal v_totalintra+v_totalinter\n\n")

        f.write(f'fix nbonds all print v_s "$(step) ${{allbonds}}" '
                f'file ../stepStrain{strainFraction}_output/nbonds.dat screen no title "# step nbonds"\n\n')

        f.write(f"compute bondedatomid1 all property/local batom1\n")
        f.write(f"compute bondedatomid2 all property/local batom2\n")
        f.write(f"compute btype all property/local btype\n")
        f.write(f"compute bondforce all bond/local fx fy fz\n")
        f.write(f"compute bonddir all bond/local dx dy dz\n")
        f.write(f"compute bondlen all bond/local dist\n\n")

        f.write(f"compute angles all angle/local theta\n")
        f.write(f"compute angle_pe all angle/local eng\n\n")

        f.write(f"dump bondinfo all local {Nwrite} ../stepStrain{strainFraction}_output/bondinfo.dat"
                f" index c_bondedatomid1 c_bondedatomid2"
                f" c_bondforce[*] c_bonddir[*] c_bondlen\n")
        f.write(f"dump_modify bondinfo every v_s\n")

        f.write(f"dump angles all local {Nwrite} ../stepStrain{strainFraction}_output/moleculeangles.dat"
                f" index c_angles c_angle_pe\n\n")
        f.write(f"dump_modify angles sort id\n")
        f.write(f"dump_modify angles every v_s\n")
        f.write(f"dump_modify 1 every v_s\n")
        f.write(f"dump_modify 1 sort id\n")
        f.write(f"neighbor 0.5 bin\n")
        f.write(f"neigh_modify every 1 delay 2 check yes\n\n")

        f.write(f"run 0\n\n")
        

        f.write(f"run 10\n\n")

        # shear to certain tilt factor
        f.write(f"fix shear all deform 1 xy final {boxLength * strainFraction} remap v\n")
        f.write(f"run {int(Nsteps * 0.04)}\n\n")

        # hold at fixed strain
        f.write(f"unfix shear\n")
        f.write(f"run {Nsteps * 3}\n")

    print(f"made step strain input file for strain fraction = {strainFraction}")
