#!/usr/bin/python

#FILE DESCRIPTION=======================================================

# Python script to set up and run bread baking simulations according to 
# Zhang et al. https://doi.org/10.1002/aic.10518

# IMPORTS===============================================================
import sys
from OF_caseClass import OpenFOAMCase
import numpy as np
from blockMeshDictClassV8 import *
from meshGeneration import *
import re
import matplotlib.pyplot as plt
import os
from myAddFcs import *


# CASE FOLDERS==========================================================
baseCaseDir = '../tutorials/bread2DNicMR/' # -- base case for simulation
outFolder = '../ZZ_cases/00_breads/91_ref_/'
# outFolder = '../ZZ_cases/00_breads/newImpl_lambda04const_tortClo40_tortOpen10_3_kmpClosed1_open02_newKin/'

# WHAT SHOULD RUN=======================================================
prepBlockMesh = True    # -- preparation of the blockMeshDict script
makeGeom = True # -- creation of the geometry for computation
runDynSim = True    # -- run simulation
# prepBlockMesh = False    # -- preparation of the blockMeshDict script
# makeGeom = False # -- creation of the geometry for computation
# runDynSim = False    # -- run simulation
runPostProcess = True   # -- run post-processing
# runPostProcess = False   # -- run post-processing
# runWithSlurm = True
runWithSlurm = False

withKynuti = True
withKynuti = False
timeKynuti = 0
TKynuti = 300
timeStepKynuti = 5

# DEFINE PARAMETERS=====================================================
'''Geometry parameters'''
mSStep = 0.04e-2 # -- aproximate computational cell size
rLoaf = 6.5e-2 / 2  # -- loaf radius                
hLoaf = 6.5e-2  # -- loaf height
arcL = 3.2e-2    # -- length of the arc at the side of the bread   

'''Internal transport parameters'''
DFree = 2.6e-5    # -- free volumetric difusivity of the water vapors in CO2 at 300 K
Dl = 1.6e-9  # -- liquid water difusivity in the dough
tortOpen = 1.5   # -- tortuosity
tortClosed = 1500   # -- tortuosity

# -- heat conductivity of the dough material with porosity 0, i.e. the 
# -- absolute term in equation (5) in 
# -- https://doi.org/10.1016/j.fbp.2008.04.002
lambdaS = 0.42

# -- intrinsic gas permeabilities of raw and baked bread
# gasPermeabilityRaw = 1.3e-14
# gasPermeabilityRaw = 3.7e-14
gasPermeabilityRaw = 4.5e-14
gasPermeabilityRaw = 0.1e-13
gasPermeabilityRaw = 1e-17
# gasPermeabilityRaw = 1.5e-14
# gasPermeabilityRaw = 0.3e-14
# gasPermeabilityRaw = 2e-14
gasPermeabilityBaked = 1e-11

# -- heat capacities for the individual phases
# CpS = 1130   # -- solid phase
CpS = 1800   # -- solid phase
CpG = 853  # -- CO2
CpVapor = 1878 # -- water vapors
CpL = 4200  # -- liquid phase

# -- mass densities for the individual phases
rhoS = 507  # -- solid density    
rhoS = 726  # -- solid density    
# rhoS = 764  # -- solid density    
# rhoL = 1000  # -- liquid density 
# -- initial dough volumetric fraction
# alphaD0 = 0.25   
alphaD0 = 0.24883  

'''Evaporation and CO2 generation parameters'''
# -- evaporation / condensation coeficient in Hertz-Knudsen equation
kMPCOpen = 0.5
# kMPCClosed = 0.01
kMPCClosed = kMPCOpen

# -- parameters for Oswin model (https://doi.org/10.1016/0260-8774(91)90020-S) (legacy -- not used)
evCoef1 = -0.0071
evCoef2 = 4.5
n = 0.38

# -- pre-exponential factor and Tm in CO2 generation kinetics in equation (32) in https://doi.org/10.1002/aic.10518 (kg/m^3/s)
R0 = 2e-3  
# R0 = 1.2e-3  
# R0 = 1.8e-3  
Tm = 313
deltaT = 14

# R0 = 1.8e-3
# # Tm = 313
# deltaT = 14

'''Mechanical properties'''
withDeformation = 1 # -- turn on (1) /off (0) deformation
# withDeformation = 0 # -- turn on (1) /off (0) deformation
nu = 0.14   # -- Poisson ratio
# nu = 0.45   # -- Poisson ratio POZORRRRRR
E = 30000   # -- Youngs modulus
muInfRaw = 50   # kappa = 2*mu*nu/(1-2*nu)   
muV1Raw = 25000 
# muV1Raw = 7500 
etaRef = 50000 
# muV1Raw = 50000 
# muV1Raw = 12000 
bakedCoeff = 14
tau1 = 3.4
bakedForTau = 10
bakedForSV = 1
TOpenG = 65
# TOpenG = 85


'''Numerics'''
timeStep = 0.5    # -- computational time step
plusTime1 = 2400 # -- how long to run with deformation
plusTime2 = 0 # -- how long to run without deformation
writeInt = 30   # -- how often to write results
nIter = 100  # -- number of iterations in each time step
dynSolver = 'breadBakingFoamMR'   # -- used solver
nCores = 8 # -- number of cores to run the simulation

# TRelaxAfter = 0.3

# -- relaxation factors
DRelax = 1
TRelax =      0.7
omegaCRelax = 0.7
omegaVRelax = 0.7
pGRelax =     0.7
DFinalRelax = 1

'''Boundary conditions'''
kG = 0.01   # -- external mass transfer coeficient
alphaG = 17 # -- external heat transfer coeficient 
alphaG = 20 # -- external heat transfer coeficient 
alphaGBot = 17 # -- external heat transfer coeficient 
TOven = 200+273

'''Post-processing'''
fig, axs = plt.subplots(4, 1, figsize=(9, 21))  # figure with plots

# outFolder = '../ZZ_cases/00_breads/x4_008_newTau_tau_%g_Dl_%g_kOp_%g_kCl_%g_torOp_%g_torCl_%g_lambdaS_%g_R0_%g_perm_%g/'%(tau1, Dl, kMPCOpen, kMPCClosed, tortOpen, tortClosed, lambdaS, R0, gasPermeabilityRaw)
outFolder = '../ZZ_cases/02_00MRnic/90_gentle_ElFree_torC15k_aB_17_faster_CO2_095_etaRef_%g_mSStep_%g_pGFlux_DL_%g_nIterAfter_10_nIterBak_%g_prevKin_permRaw_%g_permBak_%g_tau_%g_bTau_%g_bForSv_%g_TOpenG_%g_bakCoeff_%g_muVRaw_%g_nu_%g_muInfRaw_%g_kMPC_%g/' %(etaRef, mSStep, Dl, nIter, gasPermeabilityRaw, gasPermeabilityBaked, tau1, bakedForTau, bakedForSV, TOpenG, bakedCoeff, muV1Raw,nu,muInfRaw,kMPCOpen)
# outFolder = '../ZZ_cases/02_0nic/68_test/' 
# outFolder = '../ZZ_cases/02_00MRnic/93_gentle_ElFree_torC15k_aB_17_faster_CO2_095_etaRef_50000_mSStep_0.0003_pGFlux_DL_1.6e-09_nIterAfter_10_nIterBak_300_prevKin_permRaw_5e-16_permBak_1e-11_tau_3.4_bTau_10_bForSv_1_TOpenG_65_bakCoeff_14_muVRaw_25000_nu_0.14_muInfRaw_50_kMPC_0.5/' 

# SCRIPT ITSELF (DO NOT EDIT)===========================================                       
# -- create OpenFOAMCase object to change values in dictionaries
baseCase = OpenFOAMCase()
baseCase.loadOFCaseFromBaseCase(baseCaseDir)
baseCase.changeOFCaseDir(outFolder)
if runDynSim:
    baseCase.copyBaseCase()

# OTHER COMPUTATIONS====================================================
dA = mSStep
dX, dY, dZ = dA, dA, dA                                  
x0 = y0 = z0 = 0.0      
grX = grY = grZ = "1.0"
lambdaInfRaw = 2*muInfRaw*nu/(1-2*nu)
muV2Raw = 0
lambdaVRaw = 2*muV1Raw*nu/(1-2*nu)
# lambdaVRaw = 0
muInfBaked = muInfRaw * bakedCoeff
lambdaInfBaked = 2*muInfBaked*nu/(1-2*nu)
tau2 = 1
tGelat = 65
tau0 = 10

# -- prepare blockMeshDict using luckas python class
if prepBlockMesh:
    # prep2DMeshZhang(arcL, rLoaf, hLoaf, x0, y0, z0, dA, dX, dY, dZ, grX, grY, grZ, baseCase)
    # prep2DMeshNic(arcL, rLoaf, hLoaf, x0, y0, z0, dA, dX, dY, dZ, grX, grY, grZ, baseCase)
    # prep2DMeshSphereOGrid(arcL, rLoaf, hLoaf, x0, y0, z0, dA, dX, dY, dZ, grX, grY, grZ, baseCase)
    prep2DMeshCylinderOGrid(arcL, rLoaf, hLoaf, x0, y0, z0, dA, dX, dY, dZ, grX, grY, grZ, baseCase, supTh=1e-3)
    

# CHANGE THE PARAMETERS IN OPENFOAM DICTIONARIES========================
# 1) BOUNDARY CONDITIONS
# -- change in tutorial case
baseCase.setParameters(
    [
        ['0.org/T', 'alpha', str(alphaG), 'sides'],
        ['0.org/T', 'alpha', str(alphaGBot), 'bottom'],
    ]
)

if withKynuti:
    # -- change external temperature
    with open(os.path.join(baseCase.dir, "constant", "TInfTable"), "w") as fl:
        fl.writelines("(\n")
        fl.writelines("\t(0\t%f)\n"%TKynuti)
        fl.writelines("\t(%d\t%f)\n"%(timeKynuti, TKynuti))
        fl.writelines("\t(%f\t%f)\n"%(timeKynuti + 0.1, TOven))
        fl.writelines("\t(%d\t%f)\n"%(100000, TOven))
        fl.writelines(")\n")

# 2) constant/transportProperties
baseCase.setParameters(
    [
        ['constant/transportProperties', 'withDeformation', str(withDeformation), ''],
        ['constant/transportProperties', 'gasPermeabilityRaw', str(gasPermeabilityRaw), ''],
        ['constant/transportProperties', 'gasPermeabilityBaked', str(gasPermeabilityBaked), ''],
        # ['constant/transportProperties', 'tort', str(tort), ''],
        ['constant/transportProperties', 'tortOpen', str(tortOpen), ''],
        ['constant/transportProperties', 'tortClosed', str(tortClosed), ''],
        ['constant/transportProperties', 'alphaD0', str(alphaD0), ''],
        ['constant/transportProperties', 'TOpenG', str(TOpenG), ''],
    ]
)

# 3) constant/thermophysicalProperties
baseCase.setParameters(
    [
        ['constant/thermophysicalProperties', 'lambda', str(lambdaS), 'solid'],
        ['constant/thermophysicalProperties', 'rho', str(rhoS), 'solid'],
        ['constant/thermophysicalProperties', 'Cp', str(CpS), 'solid'],
        # ['constant/thermophysicalProperties', 'rho', str(rhoL), 'liquid'],
        ['constant/thermophysicalProperties', 'Cp', str(CpL), 'liquid'],
        ['constant/thermophysicalProperties', 'Cp', str(CpG), 'CO2'],
        ['constant/thermophysicalProperties', 'Cp', str(CpVapor), 'vapor'],
        ['constant/thermophysicalProperties', 'D', str(DFree), 'transport'],
        ['constant/thermophysicalProperties', 'Dl', str(Dl), 'transport'],

    ]
)

# 4) constant/reactiveProperties
# -- parameters for evaporation and CO2 generation
baseCase.setParameters(
    [
        ['constant/reactiveProperties', 'kMPCOpen', str(kMPCOpen), 'evaporation'],
        ['constant/reactiveProperties', 'kMPCClosed', str(kMPCClosed), 'evaporation'],
        ['constant/reactiveProperties', 'evCoef1', str(evCoef1), 'evaporation'],
        ['constant/reactiveProperties', 'evCoef2', str(evCoef2), 'evaporation'],
        ['constant/reactiveProperties', 'R0', str(R0), 'fermentation'],
        ['constant/reactiveProperties', 'Tm', str(Tm), 'fermentation'],
        ['constant/reactiveProperties', 'deltaT', str(deltaT), 'fermentation'],
        ['constant/reactiveProperties', 'nCoef', str(n), 'evaporation'],
    ]
)
        
# 5 system/controlDict
baseCase.setParameters(
    [
        ['system/controlDict', 'endTime', str(plusTime1), ''],
        ['system/controlDict', 'deltaT', '%.5g'%timeStep, ''],
        ['system/controlDict', 'writeInterval', '%.5g'%writeInt, ''],
    ]
)

# 6) fvSolutions
baseCase.setParameters(
    [
        ['system/fvSolution', 'nOuterCorrectors', str(nIter), 'PIMPLE'],
        ['system/fvSolution', 'D', str(DRelax), 'fields'],
        ['system/fvSolution', 'pG', str(pGRelax), 'fields'],
        ['system/fvSolution', 'T', str(TRelax), 'fields'],
        ['system/fvSolution', 'omegaC', str(omegaCRelax), 'fields'],
        ['system/fvSolution', 'omegaV', str(omegaVRelax), 'fields'],
        ['system/fvSolution', 'DFinal', str(DFinalRelax), 'fields'],
    ]
)

# 7) mechanical properties
baseCase.setParameters(
    [
        ['constant/mechanicalProperties', 'nu', str(nu), 'bread'],
        ['constant/mechanicalProperties', 'E', str(E), 'bread'],
        ['constant/mechanicalProperties', 'muInfRaw', str(muInfRaw), 'bread'],
        ['constant/mechanicalProperties', 'lambdaInfRaw', str(lambdaInfRaw), 'bread'],
        ['constant/mechanicalProperties', 'muV1Raw', str(muV1Raw), 'bread'],
        ['constant/mechanicalProperties', 'muV2Raw', str(muV2Raw), 'bread'],
        ['constant/mechanicalProperties', 'lambdaVRaw', str(lambdaVRaw), 'bread'],
        ['constant/mechanicalProperties', 'muInfBaked', str(muInfBaked), 'bread'],
        ['constant/mechanicalProperties', 'lambdaInfBaked', str(lambdaInfBaked), 'bread'],
        ['constant/mechanicalProperties', 'tau1', str(tau1), 'bread'],
        ['constant/mechanicalProperties', 'bakedForTau', str(bakedForTau), 'bread'],
        ['constant/mechanicalProperties', 'bakedForSV', str(bakedForSV), 'bread'],
        ['constant/mechanicalProperties', 'etaRef', str(etaRef), 'bread'],
        ['constant/mechanicalProperties', 'tau2', str(tau2), 'bread'],
        ['constant/mechanicalProperties', 'tGelat', str(tGelat), 'bread'],
        ['system/decomposeParDict', 'numberOfSubdomains', str(nCores), ''],
    ]
)

# -- prepare geom
if makeGeom:
    baseCase.runCommands(
        [
            'chmod 755 ./* -R',
            'blockMesh > log.blockMesh',
            # 'extrudeMesh > log.extrudeMesh',
            # 'topoSet > log.topoSet',
            # 'createPatch -overwrite > log.createPatch',
            'rm -rf 0',
            'cp -r 0.org 0',
            'mkdir 0/solid/',
            'mkdir 0/mould/',
            'splitMeshRegions -cellZones -overwrite > log.splitMeshRegions',
            'cp 0/* 0/solid',
            'cp 0/* 0/mould',
            'rm 0/cellToRegion',
            'rm 0/mould/cellToRegion',
            'rm 0/solid/cellToRegion',
            # 'initPField > log.initP',
            'paraFoam -touch',
            'mkdir constant/solid',
            'mkdir system/solid',
            'mkdir constant/mould',
            'mkdir system/mould',
            'cp constant/* constant/solid/',
            'cp system/* system/solid/',
            'cp constant/* constant/mould/',
            'cp system/* system/mould/',
        ]
    )

if withKynuti:
    baseCase.setParameters(
        [
            ['system/controlDict', 'endTime', str(timeKynuti), ''],
            ['system/controlDict', 'deltaT', '%.5g'%timeStepKynuti, ''],
        ]
    )
    baseCase.runCommands(
        [
            'decomposePar -allRegions > log.decomposePar',
        ]
    )
    if runWithSlurm:
        baseCase.runCommands(
            [            
                'srun -n%d %s -parallel > log.Kynuti' %(nCores, dynSolver),
            ]
        )
    else:
        baseCase.runCommands(
            [            
                'foamJob -parallel -screen %s > log.Kynuti' %(dynSolver),
            ]
        )


# RUN THE SIMULATION====================================================
if runDynSim:
    if withKynuti:
        baseCase.setParameters(
            [
                ['system/controlDict', 'endTime', str(timeKynuti + plusTime1), ''],
                ['system/controlDict', 'deltaT', '%.5g'%timeStep, ''],
            ]
        )
    if nCores > 1:
        baseCase.setParameters(
            [
                ['system/decomposeParDict', 'numberOfSubdomains', str(nCores), '']
            ]
        )
        if not withKynuti:
            baseCase.runCommands(
                [
                    # 'cp system/decomposeParDict system/solid/',
                    # 'cp system/decomposeParDict system/mould/',
                    'decomposePar -region solid > log.decomposePar',
                    'decomposePar -region mould > log.decomposePar',
                ]
            )
        if runWithSlurm:
            baseCase.runCommands(
                [            
                    'srun -n%d %s -parallel > log.%s' %(nCores, dynSolver, dynSolver),
                ]
            )
        else:
            baseCase.runCommands(
                [            
                    'foamJob -parallel -screen %s > log.%s' %(dynSolver, dynSolver),
                ]
            )
    else:
        if runWithSlurm:
            baseCase.runCommands(
                [            
                    'srun -n1 %s > log.%s' %(dynSolver, dynSolver),
                ]
            )
        else:
            baseCase.runCommands(
                [            
                    ' %s > log.%s' %(dynSolver, dynSolver),
                ]
            )

    # -- run the rest of the simualation without further deformation
    if plusTime2 > 0:
        baseCase.setParameters(
            [
                ['system/controlDict', 'endTime', str(timeKynuti + plusTime1 + plusTime2), ''],
                ['constant/transportProperties', 'withDeformation', '0', ''],
                ['system/fvSolution', 'T', str(TRelaxAfter), 'fields'],
            ]
        )
        if nCores > 1:
            if runWithSlurm:
                baseCase.runCommands(
                    [            
                        'srun -n%d %s -parallel > log.%s_2' %(nCores, dynSolver, dynSolver),
                    ]
                )
            else:
                baseCase.runCommands(
                    [            
                        'foamJob -parallel -screen %s > log.%s_2' %(dynSolver, dynSolver),
                    ]
                )
        else:
            if runWithSlurm:
                baseCase.runCommands(
                    [            
                        'srun -n1 %s > log.%s_2' %(dynSolver, dynSolver),
                    ]
                )
            else:
                baseCase.runCommands(
                    [            
                        ' %s > log.%s_2' %(dynSolver, dynSolver),
                    ]
                )
        
# POST-PROCESSING=======================================================
if runPostProcess:
    # -- load the experimental data
    TExpCenter = np.loadtxt(baseCaseDir + 'ZZ_dataForPostProcessing/exp_Zhang_center.dat', delimiter=';')
    TSimNicA = np.loadtxt(baseCaseDir + 'ZZ_dataForPostProcessing/simNic_A.dat', delimiter='\t')
    TSimNicCrust = np.loadtxt(baseCaseDir + 'ZZ_dataForPostProcessing/simNic_crust.dat', delimiter='\t')
    TExpSurface = np.loadtxt(baseCaseDir + 'ZZ_dataForPostProcessing/exp_Zhang_surface.dat', delimiter=';')
    DExp = np.loadtxt(baseCaseDir + 'ZZ_dataForPostProcessing/exp_Zhang_D.dat', skiprows=1)
    moistureExp = np.loadtxt(baseCaseDir + 'ZZ_dataForPostProcessing/moistNic.dat', skiprows=0, delimiter='\t')
    SimNicCO2Out = np.loadtxt(baseCaseDir + 'ZZ_dataForPostProcessing/simNic_CO2Out.dat', skiprows=0, delimiter='\t')
    simNicHeight = np.loadtxt(baseCaseDir + 'ZZ_dataForPostProcessing/simNic_height.dat', skiprows=0, delimiter='\t')
    
    # -- run post-processing tasks
    if nCores == 1:
        baseCase.updateTimes()
        baseCase.runCommands(
            [
                'postProcess -func "probeZhang" -dict system/probeZhang > log.postProcess',
                # 'postProcess -func "patchIntegrate(CO2Flux,name=sides)" > log.CO2Flux',
                'rm -rf 0',
                'intMoisture > log.intMoisture',
            ]
        )
    else:
        baseCase.updateTimesParallel()
        if runWithSlurm:
            baseCase.runCommands(
                [
                    'srun -n%d -N1 postProcess -parallel -func "probeZhang" -dict system/probeZhang > log.postProcess'%(nCores),
                    # 'srun -n%d postProcess -parallel -func "patchIntegrate(CO2Flux,name=sides)" > log.CO2Flux'%(nCores),
                    'rm -rf processor*/0',
                    'srun -n%d -N1 intMoisture -parallel > log.intMoisture'%(nCores),
                    'srun -n%d -N1  TLFProbe  -parallel -point "(-0.001941176470588231 0.009585798816568056 0)" > log.TPointA'%(nCores),
                    'srun -n%d -N1  TLFProbe  -parallel -point "(-0.032 1e-6 0)" > log.TPointE'%(nCores),
                    'srun -n%d -N1  TLFProbe  -parallel -point "(-0.0278 0.01 0)" > log.TPointD'%(nCores),
                    'srun -n%d -N1 postProcess -func "patchIntegrate(name=sides,field=jCO2Surf,jCO2Surf)" -parallel > log.sides'%(nCores), 
                    'srun -n%d -N1 postProcess -func "patchIntegrate(name=bottom,field=jCO2Surf,jCO2Surf)" -parallel > log.bottom'%(nCores), 
                    # 'srun -n%d -N1  TLFProbe  -parallel -point "(-0.001941176470588231 0.009585798816568056 0)" > log.TPointA'%(nCores),
                ]
            )
        else:
            baseCase.runCommands(
                [
                    'foamJob -parallel -screen postProcess -func "probeZhang" -dict system/probeZhang -region solid > log.postProcess',
                    # 'foamJob -parallel -screen postProcess -func "patchIntegrate(CO2Flux,name=sides)" > log.CO2Flux',
                    'rm -rf processor*/0',
                    'foamJob -parallel -screen intMoistureMR > log.intMoisture',
                    'foamJob -parallel -screen TLFProbeMR  -parallel -point "(0.001941176470588231 0.009585798816568056 0)" > log.TPointA',
                    'foamJob -parallel -screen TLFProbeMR  -parallel -point "(0.032 1e-6 0)" > log.TPointE',
                    'foamJob -parallel -screen TLFProbeMR  -parallel -point "(0.0278 0.01 0)" > log.TPointD',
                    'foamJob -parallel -screen postProcess -func "patchIntegrate(name=sides,field=jCO2Surf,jCO2Surf)" -parallel  -region solid > log.sides',
                    'foamJob -parallel -screen postProcess -func "patchIntegrate(name=solid_to_mould,field=jCO2Surf,jCO2Surf)" -parallel -region solid > log.bottom',
                ]
            )

    # -- gather the displacement data from probe points
    rows = []
    lines = []
    D = []
    nProbes = 1
    if nCores > 1:
        latestTime = baseCase.latestParTime
    else:
        latestTime  = baseCase.latestTime
    with open(baseCase.dir + '/postProcessing/probeZhang/solid/%d/D'%latestTime, 'r') as fl:
        lines = fl.readlines()
        lines = lines[nProbes+1:]
        # print(lines)
        for line in lines:
            parts = line.split(") (")
            first_entry = parts[0].split(maxsplit=1)
            vectors = [first_entry[1]] if len(first_entry) > 1 else []
            vectors.extend(parts[1:])

            vectors = [
                tuple(map(float, vec.replace("(", "").replace(")", "").split()))
                for vec in vectors
            ]
            rows.append(vectors)

    # -- Convert displacements to numpy array
    D = -np.array(rows)
        
    # -- Load temperature and pressure profiles in probe points
    probesT = np.loadtxt(baseCase.dir + '/postProcessing/probeZhang/solid/%d/T'%latestTime, skiprows=nProbes+1)
    probespG = np.loadtxt(baseCase.dir + '/postProcessing/probeZhang/solid/%d/pG'%latestTime, skiprows=nProbes+1)
    # CO2Out = np.loadtxt(baseCase.dir + '/postProcessing/patchIntegrate(CO2Flux,name=sides)/%d/surfaceFieldValue.dat'%latestTime, skiprows=6)
    bottom = np.loadtxt(baseCase.dir + '/postProcessing/solid/patchIntegrate(name=solid_to_mould,field=jCO2Surf,jCO2Surf)/%d/surfaceFieldValue.dat'%latestTime, skiprows=5)
    sides = np.loadtxt(baseCase.dir + '/postProcessing/solid/patchIntegrate(name=sides,field=jCO2Surf,jCO2Surf)/%d/surfaceFieldValue.dat'%latestTime, skiprows=5)
    simA = readDataFromLogFile("%s/log.TPointA" %(baseCase.dir), nCols=3)
    simD = readDataFromLogFile("%s/log.TPointD" %(baseCase.dir), nCols=3)
    simE = readDataFromLogFile("%s/log.TPointE" %(baseCase.dir), nCols=3)


    acOut = np.copy(bottom) * 0
    for i in range(acOut.shape[0]):
        acOut[i, 1] = np.sum(bottom[:i, 1] + sides[:i, 1]) * 0.21 / mSStep * 2 * writeInt
        # acOut[i, 1] = np.sum(sides[:i, 1]) * 0.21 / mSStep * 2 * writeInt

    print(simA.shape, bottom.shape, probesT.shape, D.shape)


    # -- Load total moisture evolution 
    file_path = "%s/log.intMoisture" %baseCase.dir
    skiprows = -1
    endLine = -1
    with open(file_path, "r") as file:
        lines = file.readlines()
    for lineI in range(len(lines)):
        if 'Time = ' in lines[lineI]:
            skiprows = lineI
            break
    for lineI in range(len(lines)):
        if 'End' in lines[lineI]:
            endLine = lineI
            break

    # Extract all numbers using regex
    numbers = []
    for lineI in range(skiprows, endLine):
        line = lines[lineI]
        matches = re.findall(r"[-+]?\d*\.\d+|[-+]?\d+", line)  # Matches integers and decimals
        numbers.extend(map(float, matches))  # Convert to float and add to the list

    # Convert the list to a NumPy array
    moistureSim = np.array(numbers).reshape(-1,2)

    resForDat = np.copy(simA)
    # resForDat = np.append(resForDat, sides, axis=1)
    resForDat = np.append(resForDat, acOut, axis=1)
    resForDat = np.append(resForDat, probesT, axis=1)
    resForDat = np.append(resForDat, D[:,0,:], axis=1)
    resForDat = np.append(resForDat, moistureSim, axis=1)
    resForDat = np.append(resForDat, simD, axis=1)
    resForDat = np.append(resForDat, simE, axis=1)
    header = "time\tTA\tXX\tt2\tacOut\tt3\ttCr\tt4\tDX\tDY\tt5\tmoist\tt6\tTD\txX\tt7\tTE\tXx"
    np.savetxt(os.path.join(baseCase.dir, 'resForDat.dat'), resForDat, header=header, comments='', delimiter="\t")

    # -- Temperatures
    # axs[0].plot(TExpCenter[:,0],TExpCenter[:,1], 'xr',  label='center temperature experiment')
    # axs[0].plot(TExpSurface[:,0],TExpSurface[:,1], 'xb', label='surface temperature experiment')
    axs[0].plot(TSimNicA[:,0], TSimNicA[:,1], '--r', label = 'sim Nic A')
    axs[0].plot(TSimNicCrust[:,0], TSimNicCrust[:,1], '--b', label = 'sim Nic crust')
    axs[0].plot(probesT[:,0] / 60-timeKynuti/60, probesT[:,1] - 273, 'b', label='sim our crust')
    axs[0].plot(simA[:,0] / 60-timeKynuti/60, simA[:,1] - 273, 'r', label='sim A')
    axs[0].plot(simD[:,0] / 60-timeKynuti/60, simD[:,1] - 273, label='sim D')
    axs[0].plot(simE[:,0] / 60-timeKynuti/60, simE[:,1] - 273, 'g', label='sim E')
    # axs[0].plot(probesT[:,0] / 60-timeKynuti/60, probesT[:,2] - 273, 'b', label='center temperature simulation')
    axs[0].set_xlabel("time (min)")
    axs[0].set_ylabel("T (°C)")
    # axs[0].set_xlim(0, 15)
    axs[0].set_title("Temperature evolution in the center and at the surface")
    axs[0].legend()

    # -- Moisture
    axs[1].plot(moistureSim[:,0] / 60 -timeKynuti/60, moistureSim[:,1] / 10, 'b', label='sim our')
    axs[1].plot(moistureExp[:,0] , moistureExp[:,1], '--b', label='sim Nic')
    axs[1].set_xlabel("time (min)")
    axs[1].set_ylabel("total moisture content (-)")
    # axs[1].set_xlim(0,15)
    axs[1].set_title("Total moisture content in the the bread")
    axs[1].legend()

    axs[2].plot(SimNicCO2Out[:,0], SimNicCO2Out[:,1], '--b', label='sim Nic')
    axs[2].plot(bottom[:,0] / 60-timeKynuti/60, acOut[:,1], 'b', label='surface pressure simulation')
    axs[2].set_xlabel("time (min)")
    # axs[2].set_ylabel("p (Pa)")
    # axs[2].set_xlim(0, 15)
    axs[2].set_title("CO2 release")
    axs[2].legend()
    # print(probesT[1:,0] / 60, D[:, 0, 0])

    # -- Displacement
    # axs[3].plot(probesT[1:,0] / 60-timeKynuti/60, D[:, 1, 1], 'b', label='simulation DY')
    axs[3].plot(probesT[:,0] / 60-timeKynuti/60, D[:, 0, 0] / 0.065 * 100, 'b', label='sim our')
    # axs[3].plot(DExp[:,0] / 60, DExp[:,1], 'xr', label='experimental DX')
    # axs[3].plot(DExp[:,0] / 60, DExp[:,2], 'xb', label='experimental DY')
    axs[3].plot(simNicHeight[:,0], simNicHeight[:,1], '--b', label='sim Nic')
    axs[3].set_xlabel("time (min)")
    axs[3].set_ylabel("displacement in X and Y directions")
    # axs[3].set_xlim(0,15)
    axs[3].set_title("Displecement of the bread in vertical (X) and horizontal (Y) directions")
    axs[3].legend()

    # axs[4].plot(CO2Out[:,0] / 60, CO2Out[:,1], 'b', label='CO2 flux simulation')
    # fig.tight_layout()

    # print("CO2Out: ", np.sum(CO2Out[:,1]) * writeInt)

    plt.savefig(baseCase.dir + 'postProcessingPlot.png')
    np.savetxt(os.path.join(baseCase.dir, 'temperatureProbe.dat'), probesT, header='time\tcenter\tsurface\ttop', comments='')
    np.savetxt(os.path.join(baseCase.dir, 'moisture.dat'), moistureSim, header='time\tmoisture', comments='')
                                        
