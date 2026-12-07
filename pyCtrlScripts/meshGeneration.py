#!/usr/bin/python

#FILE DESCRIPTION=======================================================

# Python script to create blockMeshDict for bread geometry generation

# IMPORTS===============================================================
import numpy as np
import math
from blockMeshDictClassV8 import *

def prep2DMeshZhang(obloukL, rLoaf, hLoaf, x0, y0, z0, dA, dX, dY, dZ, grX, grY, grZ, baseCase):
    if not obloukL == 0:
        wAng = 5
        # -- preparation of the blockMeshDictFile for geometry generation
        yMax = dZ/math.atan(wAng/180*math.pi*0.5)                   # -- yMax from wedge angle
        fvMesh = mesh()                                             # -- create mesh
        nCZ = 1                                                     # -- wedge

        posunBodu1 = -1e-3
        posunBodu2 = -3e-3
        p1 = 0.5
        
        # viceNaKraji = 5
        # viceNaKraji2 = 2
        
        viceNaKraji = 2
        viceNaKraji2 = 1.5
        
        r1 = rLoaf - obloukL 
        h1 = hLoaf - obloukL
        
        bod1 = [h1-posunBodu1, r1 - posunBodu1]
        
        h2 = hLoaf - 3 * obloukL
        
        body = np.array([
            [hLoaf / 2 - obloukL, 0],                                #0
            [hLoaf / 2 - obloukL - posunBodu1, r1 - posunBodu1],                               #1
            [h2 / 2 - posunBodu2, r1 + obloukL / 2- posunBodu2/5],                 #2
            [hLoaf / 2 - obloukL, rLoaf],               #3
            [hLoaf / 2 - obloukL / 2, 0],                  #4
            [hLoaf / 2 - obloukL / 2 - posunBodu2/5, rLoaf - 1.5 * obloukL- posunBodu2],   #5
            # [hLoaf / 2 - obloukL / 2, rLoaf - obloukL /2], #6
            [hLoaf / 2 - obloukL + math.sin(math.pi/4) * obloukL, rLoaf - obloukL  + math.sin(math.pi/4) * obloukL], #6
            [hLoaf / 2, rLoaf - obloukL],                   #7
            [hLoaf / 2, 0]                                  #8
        ])
        
        bodyArc = np.array([
            [hLoaf / 2 - obloukL + math.cos(3*math.pi/4) * obloukL, rLoaf - obloukL + math.sin(3*math.pi/4) * obloukL],
            [hLoaf / 2 - obloukL + math.cos(math.pi/8) * obloukL, rLoaf - obloukL + math.sin(math.pi/8) * obloukL],
            # [hLoaf / 2 - obloukL + math.cos(math.pi/8) * obloukL, rLoaf - obloukL + math.sin(math.pi/8)],
            # [hLoaf / 2 - obloukL + math.sin(math.pi/4) * obloukL, rLoaf - obloukL + math.sin(math.pi/4)],
        ])
        body = np.append(body, body, axis=0)
        body[9:,0] = -body[9:,0]
        bodyArc = np.append(bodyArc, bodyArc, axis=0)
        bodyArc[2:,0] = -bodyArc[2:,0]

        gr1 = "1"
        # gr1 = "0.75"
        # gr2 = "2"
        nCX = int(round(abs(body[0][0]-body[9][0])/dX))
        nCY = int(round(abs(body[0][1]-body[1][1])/dY))
        nCX0 = nCX
        nCY1 = nCY
        
        nCY = int(round(2**0.5*abs(body[1][1]-body[2][1])/dY))
        nCY2 = nCY * viceNaKraji2
        
        nCX = int(round(abs(body[6][0]-body[1][0])/dX))
        # nCY = int(round(abs(body[0][1]-body[1][1])/dY))
        # nCY1 = nCY
        nCX2 = nCX * viceNaKraji
        
        nCX = int(round(abs(body[0][0]-body[4][0])/dX))
        nCX1 = nCX * viceNaKraji
    
        #### 1
        # vertices
        vertices = [
            [body[9][0],  body[9][1], z0-body[9][1]/yMax*dZ],
            [body[0][0],  body[0][1], z0-body[0][1]/yMax*dZ],
            [body[1][0],  body[1][1], z0-body[1][1]/yMax*dZ],
            [body[10][0], body[10][1],z0-body[10][1]/yMax*dZ],
            [body[9][0],  body[9][1], z0+body[9][1]/yMax*dZ],
            [body[0][0],  body[0][1], z0+body[0][1]/yMax*dZ],
            [body[1][0],  body[1][1], z0+body[1][1]/yMax*dZ],
            [body[10][0], body[10][1],z0+body[10][1]/yMax*dZ],
        ]
        # neighbouring blocks
        neighbours = []
        # number of cells
        # nCX = int(round(abs(body[0][0]-body[9][0])/dX))
        # nCY = int(round(abs(body[0][1]-body[1][1])/dY))
        # nCX0 = nCX
        # nCY1 = nCY
        nCells = [nCX0, nCY1, nCZ]
        # grading
        grading = [grX, grY, grZ]
        # create the block
        block1 = fvMesh.addBlock(vertices, neighbours, nCells, grading, name = "bread1")
        
        #### 2
        # vertices
        vertices = [
            [body[10][0], body[10][1], z0-body[10][1] /yMax*dZ],
            [body[1][0],  body[1][1],  z0-body[1][1]  /yMax*dZ],
            [body[2][0],  body[2][1],  z0-body[2][1]   /yMax*dZ],
            [body[11][0], body[11][1],z0 -body[11][1]   /yMax*dZ],
            [body[10][0], body[10][1],z0 +body[10][1]  /yMax*dZ],
            [body[1][0],  body[1][1] , z0+body[1][1]   /yMax*dZ],
            [body[2][0],  body[2][1] , z0+body[2][1]   /yMax*dZ],
            [body[11][0], body[11][1],z0 +body[11][1]  /yMax*dZ],
        ]
        # neighbouring blocks
        neighbours = []
        # number of cells

        nCells = [nCX0, nCY2, nCZ]
        # grading
        grading = [grX, grY, grZ]
        # create the block
        block2 = fvMesh.addBlock(vertices, neighbours, nCells, grading, name = "bread1")
        
        #### 3
        # vertices
        vertices = [
            [body[11][0], body[11][1], z0-body[11][1] /yMax*dZ],
            [body[2][0],  body[2][1],  z0-body[2][1]  /yMax*dZ],
            [body[3][0],  body[3][1],  z0-body[3][1]   /yMax*dZ],
            [body[12][0], body[12][1],z0 -body[12][1]   /yMax*dZ],
            [body[11][0], body[11][1],z0 +body[11][1]  /yMax*dZ],
            [body[2][0],  body[2][1],  z0+body[2][1]   /yMax*dZ],
            [body[3][0],  body[3][1],  z0+body[3][1]   /yMax*dZ],
            [body[12][0], body[12][1],z0 +body[12][1]  /yMax*dZ],
        ]
        # neighbouring blocks
        neighbours = []
        # number of cells
        # nCX = int(round(abs(body[6][0]-body[1][0])/dX))
        # # nCY = int(round(abs(body[0][1]-body[1][1])/dY))
        # # nCY1 = nCY
        # nCX2 = nCX * viceNaKraji
        nCells = [nCX0, nCX2, nCZ]
        # grading
        grading = [grX, grY, grZ]
        # create the block
        block3 = fvMesh.addBlock(vertices, neighbours, nCells, grading, name = "bread1")

        #### 4
        # vertices
        vertices = [
            [body[0][0], body[0][1], z0-body[0][1]/yMax*dZ],
            [body[4][0], body[4][1], z0-body[4][1]/yMax*dZ],
            [body[5][0], body[5][1], z0-body[5][1]/yMax*dZ],
            [body[1][0], body[1][1], z0-body[1][1]/yMax*dZ],
            [body[0][0], body[0][1], z0+body[0][1]/yMax*dZ],
            [body[4][0], body[4][1], z0+body[4][1]/yMax*dZ],
            [body[5][0], body[5][1], z0+body[5][1]/yMax*dZ],
            [body[1][0], body[1][1], z0+body[1][1]/yMax*dZ],
        ]
        # neighbouring blocks
        neighbours = []
        # number of cells

        nCells = [nCX1, nCY1, nCZ]
        # grading
        grading = [grX, grY, grZ]
        # create the block
        block4 = fvMesh.addBlock(vertices, neighbours, nCells, grading, name = "bread1")
        
        
        #### 5
        # vertices
        vertices = [
            [body[1][0], body[1][1], z0-body[1][1]/yMax*dZ],
            [body[6][0], body[6][1], z0-body[6][1]/yMax*dZ],
            [body[3][0], body[3][1], z0-body[3][1]/yMax*dZ],
            [body[2][0], body[2][1], z0-body[2][1]/yMax*dZ],
            [body[1][0], body[1][1], z0+body[1][1]/yMax*dZ],
            [body[6][0], body[6][1], z0+body[6][1]/yMax*dZ],
            [body[3][0], body[3][1], z0+body[3][1]/yMax*dZ],
            [body[2][0], body[2][1], z0+body[2][1]/yMax*dZ],
        ]
        # neighbouring blocks
        neighbours = []
        # number of cells
        # nCX = int(round(2**0.5*abs(body[1][1]-body[5][1])/dX))
        # nCY = int(round(abs(body[0][1]-body[1][1])/dY))
        # nCY1 = nCY
        # nCX2 = nCX
        nCells = [nCX2, nCY2, nCZ]
        # grading
        grading = [grX, grY, grZ]
        # create the block
        block5 = fvMesh.addBlock(vertices, neighbours, nCells, grading, name = "bread1")
        fvMesh.addEdge("arc", block5.retEXEZ0(), [(bodyArc[0][0], bodyArc[0][1], z0-bodyArc[0][1]/yMax*dZ)])
        fvMesh.addEdge("arc", block5.retEXEZE(), [(bodyArc[0][0], bodyArc[0][1], z0+bodyArc[0][1]/yMax*dZ)])
        
        
        #### 6
        # vertices
        vertices = [
            [body[5][0], body[5][1], z0-body[5][1]/yMax*dZ],
            [body[7][0], body[7][1], z0-body[7][1]/yMax*dZ],
            [body[6][0], body[6][1], z0-body[6][1]/yMax*dZ],
            [body[1][0], body[1][1], z0-body[1][1]/yMax*dZ],
            [body[5][0], body[5][1], z0+body[5][1]/yMax*dZ],
            [body[7][0], body[7][1], z0+body[7][1]/yMax*dZ],
            [body[6][0], body[6][1], z0+body[6][1]/yMax*dZ],
            [body[1][0], body[1][1], z0+body[1][1]/yMax*dZ],
        ]
        # neighbouring blocks
        neighbours = []
        # number of cells
        nCX = int(round(abs(body[6][0]-body[1][0])/dX))
        # nCY = int(round(abs(body[0][1]-body[1][1])/dY))
        # nCY1 = nCY
        # nCX2 = nCX
        nCells = [nCX2, nCX1, nCZ]
        # grading
        grading = [grX, grY, grZ]
        # create the block
        block6 = fvMesh.addBlock(vertices, neighbours, nCells, grading, name = "bread1")
        fvMesh.addEdge("arc", block6.retEXEZ0(), [(bodyArc[1][0], bodyArc[1][1], z0-bodyArc[1][1]/yMax*dZ)])
        fvMesh.addEdge("arc", block6.retEXEZE(), [(bodyArc[1][0], bodyArc[1][1], z0+bodyArc[1][1]/yMax*dZ)])
        # fvMesh.addEdge("arc", block6.retEY0ZE(), [(bodyArc[1][0], bodyArc[1][1], z0+bodyArc[1][1]/yMax*dZ)])
        # fvMesh.addEdge("arc", block7.retEXEZE(), [(xE4, yE4, z0+yE4/yMax*dZ)])


        
        #### 7
        # vertices
        vertices = [
            [body[4][0], body[4][1], z0-body[4][1]/yMax*dZ],
            [body[8][0], body[8][1], z0-body[8][1]/yMax*dZ],
            [body[7][0], body[7][1], z0-body[7][1]/yMax*dZ],
            [body[5][0], body[5][1], z0-body[5][1]/yMax*dZ],
            [body[4][0], body[4][1], z0+body[4][1]/yMax*dZ],
            [body[8][0], body[8][1], z0+body[8][1]/yMax*dZ],
            [body[7][0], body[7][1], z0+body[7][1]/yMax*dZ],
            [body[5][0], body[5][1], z0+body[5][1]/yMax*dZ],
        ]
        # neighbouring blocks
        neighbours = []
        # number of cells
        # nCX = int(round(abs(body[4][0]-body[8][0])/dX))
        # nCY = int(round(abs(body[0][1]-body[1][1])/dY))
        nCells = [nCX2, nCY1, nCZ]
        # grading
        grading = [grX, grY, grZ]
        # create the block
        block7 = fvMesh.addBlock(vertices, neighbours, nCells, grading, name = "bread1")
        
        #### 8
        # vertices
        vertices = [
            [body[13][0]  , body[13][1]   ,  z0-body[13][1]/yMax*dZ],
            [body[9][0]   , body[9][1]    ,  z0-body[9][1] /yMax*dZ],
            [body[10][0]  , body[10][1]   ,  z0-body[10][1]/yMax*dZ],
            [body[14][0]  , body[14][1]   ,  z0-body[14][1]/yMax*dZ],
            [body[13][0] ,  body[13][1]    , z0+body[13][1]/yMax*dZ],
            [body[9][0]  ,  body[9][1]     , z0+body[9][1] /yMax*dZ],
            [body[10][0] ,  body[10][1]    , z0+body[10][1]/yMax*dZ],
            [body[14][0] ,  body[14][1]    , z0+body[14][1]/yMax*dZ],
        ]
        # neighbouring blocks
        neighbours = []
        # number of cells
        # nCX = int(round(abs(body[4][0]-body[8][0])/dX))
        # nCY = int(round(abs(body[0][1]-body[1][1])/dY))
        nCells = [nCX1, nCY1, nCZ]
        # grading
        grading = [grX, grY, grZ]
        # create the block
        block8 = fvMesh.addBlock(vertices, neighbours, nCells, grading, name = "bread1")
        
        #### 9
        # vertices
        vertices = [
            [body[14][0]   , body[14][1]   ,   z0-body[14][1]/yMax*dZ],
            [body[10][0]   , body[10][1]   ,   z0-body[10][1]/yMax*dZ],
            [body[15][0]   , body[15][1]   ,   z0-body[15][1]/yMax*dZ],
            [body[16][0]   , body[16][1]   ,   z0-body[16][1]/yMax*dZ],
            [body[14][0]   , body[14][1]   ,   z0+body[14][1]/yMax*dZ],
            [body[10][0]   , body[10][1]   ,   z0+body[10][1]/yMax*dZ],
            [body[15][0]   , body[15][1]   ,   z0+body[15][1]/yMax*dZ],
            [body[16][0]   , body[16][1]   ,   z0+body[16][1]/yMax*dZ],
        ]  
        # neighbouring blocks
        neighbours = []
        # number of cells
        # nCX = int(round(abs(body[4][0]-body[8][0])/dX))
        # nCY = int(round(abs(body[0][1]-body[1][1])/dY))
        nCells = [nCX1, nCX2, nCZ]
        # grading
        grading = [grX, grY, grZ]
        # create the block
        block9 = fvMesh.addBlock(vertices, neighbours, nCells, grading, name = "bread1")
        fvMesh.addEdge("arc", block9.retEYEZ0(), [(bodyArc[3][0], bodyArc[3][1], z0-bodyArc[3][1]/yMax*dZ)])
        fvMesh.addEdge("arc", block9.retEYEZE(), [(bodyArc[3][0], bodyArc[3][1], z0+bodyArc[3][1]/yMax*dZ)])
    
        #### 10
        # vertices
        vertices = [
            [body[10][0]   , body[10][1]   ,   z0-body[10][1]/yMax*dZ],
            [body[11][0]   , body[11][1]   ,   z0-body[11][1]/yMax*dZ],
            [body[12][0]   , body[12][1]   ,   z0-body[12][1]/yMax*dZ],
            [body[15][0]   , body[15][1]   ,   z0-body[15][1]/yMax*dZ],
            [body[10][0]   , body[10][1]   ,   z0+body[10][1]/yMax*dZ],
            [body[11][0]   , body[11][1]   ,   z0+body[11][1]/yMax*dZ],
            [body[12][0]   , body[12][1]   ,   z0+body[12][1]/yMax*dZ],
            [body[15][0]   , body[15][1]   ,   z0+body[15][1]/yMax*dZ],
        ]  
        # neighbouring blocks
        neighbours = []
        # number of cells
        # nCX = int(round(abs(body[4][0]-body[8][0])/dX))
        # nCY = int(round(abs(body[0][1]-body[1][1])/dY))
        nCells = [nCY2, nCX2, nCZ]
        # grading
        grading = [grX, grY, grZ]
        # create the block
        block10 = fvMesh.addBlock(vertices, neighbours, nCells, grading, name = "bread1")
        
        fvMesh.addEdge("arc", block10.retEYEZ0(), [(bodyArc[2][0], bodyArc[2][1], z0-bodyArc[2][1]/yMax*dZ)])
        fvMesh.addEdge("arc", block10.retEYEZE(), [(bodyArc[2][0], bodyArc[2][1], z0+bodyArc[2][1]/yMax*dZ)])
        
        #### 11
        # vertices
        vertices = [
            [body[17][0]   , body[17][1]   ,   z0-body[17][1]/yMax*dZ],
            [body[13][0]   , body[13][1]   ,   z0-body[13][1]/yMax*dZ],
            [body[14][0]   , body[14][1]   ,   z0-body[14][1]/yMax*dZ],
            [body[16][0]   , body[16][1]   ,   z0-body[16][1]/yMax*dZ],
            [body[17][0]   , body[17][1]   ,   z0+body[17][1]/yMax*dZ],
            [body[13][0]   , body[13][1]   ,   z0+body[13][1]/yMax*dZ],
            [body[14][0]   , body[14][1]   ,   z0+body[14][1]/yMax*dZ],
            [body[16][0]   , body[16][1]   ,   z0+body[16][1]/yMax*dZ],
        ]  
        # neighbouring blocks
        neighbours = []
        # number of cells
        # nCX = int(round(abs(body[4][0]-body[8][0])/dX))
        # nCY = int(round(abs(body[0][1]-body[1][1])/dY))
        nCells = [nCX2, nCY1, nCZ]
        # grading
        grading = [grX, grY, grZ]
        # create the block
        block11 = fvMesh.addBlock(vertices, neighbours, nCells, grading, name = "bread1")
        
        bottom = list()
        bottom.append(block11.retFYZ0())
        fvMesh.addPatch("bottom", "patch", bottom)
        
        sides = list()
        sides.append(block9.retFXZE())
        sides.append(block10.retFXZE())
        sides.append(block3.retFXZE())
        sides.append(block5.retFYZE())
        sides.append(block6.retFYZE())
        sides.append(block7.retFYZE())
        fvMesh.addPatch("sides", "patch", sides)
        
        wedgeZ0 = list()
        for block in fvMesh.blocks:
            wedgeZ0.append(block.retFXY0())

        fvMesh.addPatch("wedgeZ0", "wedge", wedgeZ0)
        wedgeZE = list()
        for block in fvMesh.blocks:
            wedgeZE.append(block.retFXYE())

        fvMesh.addPatch("wedgeZE", "wedge", wedgeZE)
        
        ### WRITE ###
        fvMesh.writeBMD("%s/system/" % baseCase.dir)

    else:
        raise ValueError('Dough arc length cannot be 0.')

def prep2DMeshOurExp(rLoaf, hLoaf, x0, y0, z0, dA, dX, dY, dZ, grX, grY, grZ, baseCase, for3D=False):
    if not for3D:
        wAng = 5
        # -- preparation of the blockMeshDictFile for geometry generation
        yMax = dZ/math.atan(wAng/180*math.pi*0.5)                   # -- yMax from wedge angle
        fvMesh = mesh()                                             # -- create mesh
        nCZ = 1                                                     # -- wedge

        # -- firstBlock
        xC, yC = x0, y0
        xE, yE = xC+hLoaf, yC+rLoaf

        # vertices
        vertices = [
            [xC, yC, z0-yC/yMax*dZ],
            [xE, yC, z0-yC/yMax*dZ],
            [xE, yE, z0-yE/yMax*dZ],
            [xC, yE, z0-yE/yMax*dZ],
            [xC, yC, z0+yC/yMax*dZ],
            [xE, yC, z0+yC/yMax*dZ],
            [xE, yE, z0+yE/yMax*dZ],
            [xC, yE, z0+yE/yMax*dZ],
        ]

        # neighbouring blocks
        neighbours = []

        # number of cells
        nCX = int(round(abs(xE-xC)/dX))
        nCY = int(round(abs(yE-yC)/dY))
        nCells = [nCX, nCY, nCZ]

        # grading
        grading = [grX, grY, grZ]

        # create the block
        first = fvMesh.addBlock(vertices, neighbours, nCells, grading) 
        
        top = list()
        top.append(first.retFYZE())
        fvMesh.addPatch("top", "patch", top)

        sides = list()
        sides.append(first.retFXZE())
        fvMesh.addPatch("sides", "patch", sides)
        
        bottom = list()
        bottom.append(first.retFYZ0())
        fvMesh.addPatch("bottom", "patch", bottom)
            
        wedgeZ0 = list()
        for block in fvMesh.blocks:
            wedgeZ0.append(block.retFXY0())

        fvMesh.addPatch("wedgeZ0", "wedge", wedgeZ0)
        wedgeZE = list()
        for block in fvMesh.blocks:
            wedgeZE.append(block.retFXYE())

        fvMesh.addPatch("wedgeZE", "wedge", wedgeZE)

    else:
        fvMesh = mesh()                                             # -- create mesh
        nCZ = 1                                                     # -- wedge

        # -- firstBlock
        xC, yC = x0, y0
        xE, yE = xC+hLoaf, yC+rLoaf
        zL=1e-2
        # dZ = 1e-5

        # vertices
        vertices = [
            [xC, yC, z0],
            [xE, yC, z0],
            [xE, yE, z0],
            [xC, yE, z0],
            [xC, yC, zL],
            [xE, yC, zL],
            [xE, yE, zL],
            [xC, yE, zL],
        ]

        # neighbouring blocks
        neighbours = []

        # number of cells
        nCX = int(round(abs(xE-xC)/dX))
        nCY = int(round(abs(yE-yC)/dY))
        nCZ = int(round(abs(zL-z0)/dZ))
        nCells = [nCX, nCY, nCZ]

        # grading
        grading = [grX, grY, grZ]

        # create the block
        first = fvMesh.addBlock(vertices, neighbours, nCells, grading) 
        
        top = list()
        top.append(first.retFYZE())
        fvMesh.addPatch("top", "patch", top)

        sides = list()
        sides.append(first.retFXZE())
        fvMesh.addPatch("sides", "patch", sides)
        
        bottom = list()
        bottom.append(first.retFYZ0())
        fvMesh.addPatch("bottom", "patch", bottom)
            
        wedgeZ0 = list()
        for block in fvMesh.blocks:
            wedgeZ0.append(block.retFXY0())

        fvMesh.addPatch("wedgeZ0", "empty", wedgeZ0)
        wedgeZE = list()
        for block in fvMesh.blocks:
            wedgeZE.append(block.retFXYE())

        fvMesh.addPatch("wedgeZE", "empty", wedgeZE)

    ### WRITE ###
    fvMesh.writeBMD("%s/system/" % baseCase.dir)

def y(x, z, hLoaf, rLoaf1,rLoaf2, up=0):
    return ((1 - z**2 / rLoaf2**2 - (x - up)**2 / hLoaf**2) * rLoaf1**2)**0.5

def z(x, y, hLoaf, rLoaf1,rLoaf2, up=0):
    return ((1 - y**2 / rLoaf1**2 - (x - up)**2 / hLoaf**2) * rLoaf2**2)**0.5

def x(y, z, hLoaf, rLoaf1,rLoaf2, up=0):
    return (((1 - z**2 / rLoaf2**2 - y**2 / rLoaf1**2) * hLoaf**2)**0.5 + up)

def prep3DMeshOurExp(rLoaf1, rLoaf2, hLoaf, dX, dY, dZ, grX, grY, grZ, baseCase, for2DExtrude=False, up=0, nonDeform=False):
    # -- preparation of the blockMeshDictFile for geometry generation
    fvMesh = mesh()
    hLoaf = hLoaf - up

    nPointsForEdge = 100



    p1 = 0.45
    if not nonDeform:
        p2 = 0.7
        p3 = 0.7
        p4 = 0.57
        # impGr = "14"
        impGr = "6"
        impGr = "2"
        # impGr = "4"
        # impGr = "1"
        # impGr = "20"
        # impGr = "0.1"
        # invImpGr = "0.07"
        # invImpGr = "0.05"
        # invImpGr = "0.16666"
        # invImpGr = "0.6667"
        # invImpGr = "0.14"
        # invImpGr = "0.333"
        # invImpGr = "0.25"
        invImpGr = "0.5"
        # impGr = "0.16666"
        # invImpGr = "6"
    else:
        p2 = 0.6
        p3 = 0.8
        p4 = 0.4
        # impGr = "6"
        impGr = "0.16666"
        invImpGr = "6"


    nasobekX = 1.4

    rInZ = p1 * rLoaf2
    rInY = p1 * rLoaf1
    rInX = p1 * hLoaf

    body = np.array([
        [0, 0, 0],                                       #0
        [rInX, 0, 0],                                       #1
        [rInX, 0, rInZ],                                       #2
        [0, 0, rInZ],                                       #3
        [0, rInY, 0],                                       #4
        [rInX, rInY, 0],                                       #5
        [rInX, rInY, rInZ],                                       #6
        [0, rInY, rInZ],                                       #7
        [0, y(0, 0, hLoaf, rLoaf1,rLoaf2, up=up), 0],                                       #8
        [0, y(0, p2* rLoaf2, hLoaf, rLoaf1,rLoaf2, up=up), p2* rLoaf2],                                       #9
        [x(p3*rLoaf1, 0, hLoaf, rLoaf1,rLoaf2, up=up), p3*rLoaf1, 0],                                       #10
        [x(p4*rLoaf1, p4* rLoaf2, hLoaf, rLoaf1,rLoaf2, up=up), p4*rLoaf1, p4* rLoaf2],                                       #11
        [0, 0, z(0, 0, hLoaf, rLoaf1,rLoaf2, up=up)],                                       #12
        [x(0, p3*rLoaf2, hLoaf, rLoaf1,rLoaf2, up=up), 0, p3*rLoaf2],                                       #13 -- with edge
        [x(0, 0, hLoaf, rLoaf1,rLoaf2, up=up), 0,0 ],                                       #14 -- with edge
        
    ])

    # vertices
    vertices = [
            [body[0,0], body[0,1], body[0,2]],
            [body[1,0], body[1,1], body[1,2]],
            [body[5,0], body[5,1], body[5,2]],
            [body[4,0], body[4,1], body[4,2]],
            [body[3,0], body[3,1], body[3,2]],
            [body[2,0], body[2,1], body[2,2]],
            [body[6,0], body[6,1], body[6,2]],
            [body[7,0], body[7,1], body[7,2]],
        ]

    # neighbouring blocks
    neighbours = []

    # number of cells
    nCX = int(round(abs(rInX)/dX)*nasobekX)
    nCY = int(round(abs(rInY)/dY))
    nCZ = int(round(abs(rInZ)/dZ))
    nCells = [nCX, nCY, nCZ]

    # grading
    grading = [impGr, grY, grZ]

    # create the block
    block1 = fvMesh.addBlock(vertices, neighbours, nCells, grading)

    # vertices
    vertices = [
            [body[4,0], body[4,1], body[4,2]],
            [body[5,0], body[5,1], body[5,2]],
            [body[10,0], body[10,1], body[10,2]],
            [body[8,0], body[8,1], body[8,2]],
            [body[7,0], body[7,1], body[7,2]],
            [body[6,0], body[6,1], body[6,2]],
            [body[11,0], body[11,1], body[11,2]],
            [body[9,0], body[9,1], body[9,2]],
        ]

    # neighbouring blocks
    neighbours = []

    # number of cells
    # nCX = int(round(abs(dy)/dX))
    nCY2 = int(round(abs(rLoaf1-rInY)/dY))
    # nCZ = int(round(abs(dy)/dZ))
    nCells = [nCX, nCY2, nCZ]

    # grading
    grading = [impGr, invImpGr, grZ]

    # create the block
    block2 = fvMesh.addBlock(vertices, neighbours, nCells, grading)
    
    # # edges 
    # xTu = np.linspace(body[8,0], body[10,0], nPointsForEdge)
    # yTu = [y(xx, 0, hLoaf, rLoaf1,rLoaf2, up=up) for xx in xTu]
    # edges = []
    # for yInd in range(len(yTu)):
    #     edges.append([xTu[yInd], yTu[yInd], 0])
    # fvMesh.addEdge("polyLine", block2.retEYEZ0(), edges)

    # xTu = np.linspace(body[9,0], body[11,0], nPointsForEdge)
    # k = (body[9,2] - body[11,2]) / (body[9,0] -body[11,0])
    # a = body[9,2] - k * body[9,0]
    # zTu = [(k * xx + a) for xx in xTu]
    # edges = []
    # for yInd in range(len(xTu)):
    #     edges.append([xTu[yInd], y(xTu[yInd], zTu[yInd], hLoaf, rLoaf1,rLoaf2, up=up) , zTu[yInd]])
    # fvMesh.addEdge("polyLine", block2.retEYEZE(), edges)

    # zTu = np.linspace(body[8,2], body[9,2], nPointsForEdge)
    # yTu = [y(0, zz, hLoaf, rLoaf1,rLoaf2, up=up) for zz in zTu]
    # edges = []
    # for yInd in range(len(yTu)):
    #     edges.append([0, yTu[yInd], zTu[yInd]])
    # fvMesh.addEdge("polyLine", block2.retEX0YE(), edges)

    # edges 
    # yTu = np.linspace(body[8,1], body[10,1], nPointsForEdge)
    # xTu = [x(yy, 0, hLoaf, rLoaf1, rLoaf2,up=up) for yy in yTu]
    xTu = np.linspace(body[8,0], body[10,0], nPointsForEdge)
    yTu = [y(xx, 0, hLoaf, rLoaf1, rLoaf2,up=up) for xx in xTu]
    edges = []
    for yInd in range(len(yTu)):
        edges.append([xTu[yInd], yTu[yInd], 0])
    fvMesh.addEdge("polyLine", block2.retEYEZ0(), edges)

    yTu = np.linspace(body[9,1], body[11,1], nPointsForEdge)
    k = (body[9,2] - body[11,2]) / (body[9,1] -body[11,1])
    a = body[9,2] - k * body[9,1]
    zTu = [(k * yy + a) for yy in yTu]
    edges = []
    for yInd in range(len(yTu)):
        edges.append([x(yTu[yInd], zTu[yInd], hLoaf, rLoaf1, rLoaf2,up=up), yTu[yInd], zTu[yInd]])
    fvMesh.addEdge("polyLine", block2.retEYEZE(), edges)

    zTu = np.linspace(body[8,2], body[9,2], nPointsForEdge)
    yTu = [y(0, zz, hLoaf, rLoaf1, rLoaf2,up=up) for zz in zTu]
    edges = []
    for yInd in range(len(yTu)):
        edges.append([0, yTu[yInd], zTu[yInd]])
    fvMesh.addEdge("polyLine", block2.retEX0YE(), edges)

    # vertices
    vertices = [
            [body[3,0], body[3,1], body[3,2]],
            [body[2,0], body[2,1], body[2,2]],
            [body[6,0], body[6,1], body[6,2]],
            [body[7,0], body[7,1], body[7,2]],
            [body[12,0], body[12,1], body[12,2]],
            [body[13,0], body[13,1], body[13,2]],
            [body[11,0], body[11,1], body[11,2]],
            [body[9,0], body[9,1], body[9,2]],
        ]

    # neighbouring blocks
    neighbours = []

    # number of cells
    # nCX = int(round(abs(dy)/dX))
    # nCY2 = int(round(abs(rLoaf1-rInY)/dY))
    # nCZ2 = int(round(abs(dy)/dZ))
    nCells = [nCX, nCY, nCY2]

    # grading
    grading = [impGr, grY, invImpGr]

    # create the block
    block3 = fvMesh.addBlock(vertices, neighbours, nCells, grading)

    xTu = np.linspace(body[12,0], body[13,0], nPointsForEdge)
    zTu = [z(xx, 0, hLoaf, rLoaf1,rLoaf2, up=up) for xx in xTu]
    edges = []
    for yInd in range(len(xTu)):
        edges.append([xTu[yInd], 0, zTu[yInd]])
    fvMesh.addEdge("polyLine", block3.retEY0ZE(), edges)

    yTu = np.linspace(body[12,1], body[9,1], nPointsForEdge)
    zTu = [z(0, yy, hLoaf, rLoaf1,rLoaf2, up=up) for yy in yTu]
    edges = []
    for yInd in range(len(yTu)):
        edges.append([0, yTu[yInd], zTu[yInd]])
    fvMesh.addEdge("polyLine", block3.retEX0ZE(), edges)

    # vertices
    vertices = [
            [body[1,0], body[1,1], body[1,2]],
            [body[14,0], body[14,1], body[14,2]],
            [body[10,0], body[10,1], body[10,2]],
            [body[5,0], body[5,1], body[5,2]],
            [body[2,0], body[2,1], body[2,2]],
            [body[13,0], body[13,1], body[13,2]],
            [body[11,0], body[11,1], body[11,2]],
            [body[6,0], body[6,1], body[6,2]],
        ]

    # neighbouring blocks
    neighbours = []

    # number of cells
    # nCX = int(round(abs(hLoaf-rInX)/dX))
    # nCY2 = int(round(abs(rLoaf1-rInY)/dY))
    # nCZ2 = int(round(abs(dy)/dZ))
    nCells = [nCY2, nCY, nCZ]

    # grading
    grading = [invImpGr, grY, grZ]

    # create the block
    block4 = fvMesh.addBlock(vertices, neighbours, nCells, grading)

    yTu = np.linspace(body[14,1], body[10,1], nPointsForEdge)
    xTu = [x(yy, 0, hLoaf, rLoaf1,rLoaf2, up=up) for yy in yTu]
    edges = []
    for yInd in range(len(yTu)):
        edges.append([xTu[yInd], yTu[yInd], 0])
    fvMesh.addEdge("polyLine", block4.retEXEZ0(), edges)

    zTu = np.linspace(body[14,2], body[13,2], nPointsForEdge)
    xTu = [x(0, zz, hLoaf, rLoaf1,rLoaf2, up=up) for zz in zTu]
    edges = []
    for yInd in range(len(xTu)):
        edges.append([xTu[yInd], 0, zTu[yInd]])
    fvMesh.addEdge("polyLine", block4.retEXEY0(), edges)

    # PATCHES ###
    # -- inlet
    # inletDown = list()
    # inletDown.append(firstDown.retFYZ0())
    # fvMesh.addPatch("inlet", "wall", inletDown)

    # # -- outlet
    # outlet = list()
    # outlet.append(firstDown.retFYZE())
    # fvMesh.addPatch("outlet", "wall", outlet)

    sides = list()
    # sides.append(block2.retFXY0())
    sides.append(block2.retFXZE())
    sides.append(block3.retFXYE())
    sides.append(block4.retFYZE())
    fvMesh.addPatch("sides", "patch", sides)

    if not for2DExtrude:
        symmetry = list()
        symmetry.append(block1.retFXY0())
        symmetry.append(block1.retFXZ0())
        symmetry.append(block4.retFXZ0())
        symmetry.append(block3.retFXZ0())
        symmetry.append(block2.retFXY0())
        symmetry.append(block4.retFXY0())
        # sides.append(firstDown.retFXZE())
        # sides.append(firstDown.retFXY0())
        # sides.append(firstDown.retFYZE())
        # sides.append(firstDown.retFXYE())
        # # sides.append(firstDown.retFYZ0())
        # # fvMesh.addPatch("sides", "patch", sides)
        fvMesh.addPatch("symmetryPatch", "symmetry", symmetry)
    else:
        toExtrude = list()
        toExtrude.append(block1.retFXY0())
        toExtrude.append(block2.retFXY0())
        toExtrude.append(block4.retFXY0())
        # sides.append(firstDown.retFXZE())
        # sides.append(firstDown.retFXY0())
        # sides.append(firstDown.retFYZE())
        # sides.append(firstDown.retFXYE())
        # # sides.append(firstDown.retFYZ0())
        fvMesh.addPatch("wedgeZ0", "patch", toExtrude)
        # fvMesh.addPatch("toExtrude", "patch", toExtrude)
        
        symmetry = list()
        symmetry.append(block1.retFXZ0())
        symmetry.append(block4.retFXZ0())
        symmetry.append(block3.retFXZ0())
        fvMesh.addPatch("wedgeZE", "patch", symmetry)
        # fvMesh.addPatch("symmetryPatch", "patch", symmetry)
    
    bottom = list()
    bottom.append(block1.retFYZ0())
    bottom.append(block2.retFYZ0())
    bottom.append(block3.retFYZ0())
    fvMesh.addPatch("bottom", "wall", bottom)
    
    # walls = list()
    # fvMesh.addPatch("walls", "wall", walls)

    ### WRITE ###
    fvMesh.writeBMD("%s/system/" % baseCase.dir)


    
def prep2DMeshNic(obloukL, rLoaf, hLoaf, x0, y0, z0, dA, dX, dY, dZ, grX, grY, grZ, baseCase):
    if not obloukL == 0:
        wAng = 5
        # -- preparation of the blockMeshDictFile for geometry generation
        yMax = dZ/math.atan(wAng/180*math.pi*0.5)                   # -- yMax from wedge angle
        fvMesh = mesh()                                             # -- create mesh
        nCZ = 1                                                     # -- wedge

        posunBodu1 = -6e-3
        posunBodu2 = -6e-3

        deleni = 4
        # p1 = 0.5
        
        # viceNaKraji = 5
        # viceNaKraji2 = 2
        
        viceNaKraji = 1
        viceNaKraji2 = 1
        
        r1 = rLoaf - obloukL 
        h1 = hLoaf - obloukL
        
        bod1 = [h1-posunBodu1, r1 - posunBodu1]
        
        h2 = hLoaf - 2.3 * obloukL
        
        body = np.array([
            [hLoaf / 2 - obloukL, 0],                                #0
            [hLoaf / 2 - obloukL - posunBodu1-1.5e-3, r1 - posunBodu1],                               #1
            [h2 / 2 - posunBodu2, r1 + obloukL / 2 - posunBodu2/deleni],                 #2
            [hLoaf / 2 - obloukL, rLoaf],               #3
            [hLoaf / 2 - obloukL / 2, 0],                  #4
            [hLoaf / 2 - obloukL / 2 - posunBodu2/deleni, rLoaf - 1.5 * obloukL- posunBodu2+1e-2],   #5
            # [hLoaf / 2 - obloukL / 2, rLoaf - obloukL /2], #6
            [hLoaf / 2 - obloukL + math.sin(math.pi/4) * obloukL, rLoaf - obloukL  + math.sin(math.pi/4) * obloukL], #6
            [hLoaf / 2, rLoaf - obloukL],                   #7
            [hLoaf / 2, 0]                                  #8
        ])
        
        bodyArc = np.array([
            [hLoaf / 2 - obloukL + math.cos(3*math.pi/4) * obloukL, rLoaf - obloukL + math.sin(3*math.pi/4) * obloukL],
            [hLoaf / 2 - obloukL + math.cos(math.pi/8) * obloukL, rLoaf - obloukL + math.sin(math.pi/8) * obloukL],
            # [hLoaf / 2 - obloukL + math.cos(math.pi/8) * obloukL, rLoaf - obloukL + math.sin(math.pi/8)],
            # [hLoaf / 2 - obloukL + math.sin(math.pi/4) * obloukL, rLoaf - obloukL + math.sin(math.pi/4)],
        ])
        body = np.append(body, body, axis=0)
        body[9:,0] = -body[9:,0]
        bodyArc = np.append(bodyArc, bodyArc, axis=0)
        bodyArc[2:,0] = -bodyArc[2:,0]

        gr1 = "1"
        # gr1 = "0.75"
        # gr2 = "2"
        nCX = int(round(abs(body[0][0]-body[9][0])/dX))
        nCY = int(round(abs(body[0][1]-body[1][1])/dY))
        nCX0 = nCX*5
        nCY1 = nCY
        
        nCY = int(round(2**0.5*abs(body[1][1]-body[2][1])/dY))
        nCY2 = nCY * viceNaKraji2
        
        nCX = int(round(abs(body[6][0]-body[1][0])/dX))
        # nCY = int(round(abs(body[0][1]-body[1][1])/dY))
        # nCY1 = nCY
        nCX2 = nCX * viceNaKraji
        
        nCX = int(round(abs(body[0][0]-body[4][0])/dX))
        nCX1 = nCX * viceNaKraji
    
        #### 1
        # vertices
        vertices = [
            [body[9][0],  body[9][1], z0-body[9][1]/yMax*dZ],
            [body[0][0],  body[0][1], z0-body[0][1]/yMax*dZ],
            [body[1][0],  body[1][1], z0-body[1][1]/yMax*dZ],
            [body[10][0], body[10][1],z0-body[10][1]/yMax*dZ],
            [body[9][0],  body[9][1], z0+body[9][1]/yMax*dZ],
            [body[0][0],  body[0][1], z0+body[0][1]/yMax*dZ],
            [body[1][0],  body[1][1], z0+body[1][1]/yMax*dZ],
            [body[10][0], body[10][1],z0+body[10][1]/yMax*dZ],
        ]
        # neighbouring blocks
        neighbours = []
        # number of cells
        # nCX = int(round(abs(body[0][0]-body[9][0])/dX))
        # nCY = int(round(abs(body[0][1]-body[1][1])/dY))
        # nCX0 = nCX
        # nCY1 = nCY
        nCells = [nCX0, nCY1, nCZ]
        # grading
        grading = [grX, grY, grZ]
        # create the block
        block1 = fvMesh.addBlock(vertices, neighbours, nCells, grading, name = "bread1")
        
        #### 2
        # vertices
        vertices = [
            [body[10][0], body[10][1], z0-body[10][1] /yMax*dZ],
            [body[1][0],  body[1][1],  z0-body[1][1]  /yMax*dZ],
            [body[2][0],  body[2][1],  z0-body[2][1]   /yMax*dZ],
            [body[11][0], body[11][1],z0 -body[11][1]   /yMax*dZ],
            [body[10][0], body[10][1],z0 +body[10][1]  /yMax*dZ],
            [body[1][0],  body[1][1] , z0+body[1][1]   /yMax*dZ],
            [body[2][0],  body[2][1] , z0+body[2][1]   /yMax*dZ],
            [body[11][0], body[11][1],z0 +body[11][1]  /yMax*dZ],
        ]
        # neighbouring blocks
        neighbours = []
        # number of cells

        nCells = [nCX0, nCY2, nCZ]
        # grading
        grading = [grX, grY, grZ]
        # create the block
        block2 = fvMesh.addBlock(vertices, neighbours, nCells, grading, name = "bread1")
        
        #### 3
        # vertices
        vertices = [
            [body[11][0], body[11][1], z0-body[11][1] /yMax*dZ],
            [body[2][0],  body[2][1],  z0-body[2][1]  /yMax*dZ],
            [body[3][0],  body[3][1],  z0-body[3][1]   /yMax*dZ],
            [body[12][0], body[12][1],z0 -body[12][1]   /yMax*dZ],
            [body[11][0], body[11][1],z0 +body[11][1]  /yMax*dZ],
            [body[2][0],  body[2][1],  z0+body[2][1]   /yMax*dZ],
            [body[3][0],  body[3][1],  z0+body[3][1]   /yMax*dZ],
            [body[12][0], body[12][1],z0 +body[12][1]  /yMax*dZ],
        ]
        # neighbouring blocks
        neighbours = []
        # number of cells
        # nCX = int(round(abs(body[6][0]-body[1][0])/dX))
        # # nCY = int(round(abs(body[0][1]-body[1][1])/dY))
        # # nCY1 = nCY
        # nCX2 = nCX * viceNaKraji
        nCells = [nCX0, nCX2, nCZ]
        # grading
        grading = [grX, grY, grZ]
        # create the block
        block3 = fvMesh.addBlock(vertices, neighbours, nCells, grading, name = "bread1")

        #### 4
        # vertices
        vertices = [
            [body[0][0], body[0][1], z0-body[0][1]/yMax*dZ],
            [body[4][0], body[4][1], z0-body[4][1]/yMax*dZ],
            [body[5][0], body[5][1], z0-body[5][1]/yMax*dZ],
            [body[1][0], body[1][1], z0-body[1][1]/yMax*dZ],
            [body[0][0], body[0][1], z0+body[0][1]/yMax*dZ],
            [body[4][0], body[4][1], z0+body[4][1]/yMax*dZ],
            [body[5][0], body[5][1], z0+body[5][1]/yMax*dZ],
            [body[1][0], body[1][1], z0+body[1][1]/yMax*dZ],
        ]
        # neighbouring blocks
        neighbours = []
        # number of cells

        nCells = [nCX1, nCY1, nCZ]
        # grading
        grading = [grX, grY, grZ]
        # create the block
        block4 = fvMesh.addBlock(vertices, neighbours, nCells, grading, name = "bread1")
        
        
        #### 5
        # vertices
        vertices = [
            [body[1][0], body[1][1], z0-body[1][1]/yMax*dZ],
            [body[6][0], body[6][1], z0-body[6][1]/yMax*dZ],
            [body[3][0], body[3][1], z0-body[3][1]/yMax*dZ],
            [body[2][0], body[2][1], z0-body[2][1]/yMax*dZ],
            [body[1][0], body[1][1], z0+body[1][1]/yMax*dZ],
            [body[6][0], body[6][1], z0+body[6][1]/yMax*dZ],
            [body[3][0], body[3][1], z0+body[3][1]/yMax*dZ],
            [body[2][0], body[2][1], z0+body[2][1]/yMax*dZ],
        ]
        # neighbouring blocks
        neighbours = []
        # number of cells
        # nCX = int(round(2**0.5*abs(body[1][1]-body[5][1])/dX))
        # nCY = int(round(abs(body[0][1]-body[1][1])/dY))
        # nCY1 = nCY
        # nCX2 = nCX
        nCells = [nCX2, nCY2, nCZ]
        # grading
        grading = [grX, grY, grZ]
        # create the block
        block5 = fvMesh.addBlock(vertices, neighbours, nCells, grading, name = "bread1")
        fvMesh.addEdge("arc", block5.retEXEZ0(), [(bodyArc[0][0], bodyArc[0][1], z0-bodyArc[0][1]/yMax*dZ)])
        fvMesh.addEdge("arc", block5.retEXEZE(), [(bodyArc[0][0], bodyArc[0][1], z0+bodyArc[0][1]/yMax*dZ)])
        
        
        #### 6
        # vertices
        vertices = [
            [body[5][0], body[5][1], z0-body[5][1]/yMax*dZ],
            [body[7][0], body[7][1], z0-body[7][1]/yMax*dZ],
            [body[6][0], body[6][1], z0-body[6][1]/yMax*dZ],
            [body[1][0], body[1][1], z0-body[1][1]/yMax*dZ],
            [body[5][0], body[5][1], z0+body[5][1]/yMax*dZ],
            [body[7][0], body[7][1], z0+body[7][1]/yMax*dZ],
            [body[6][0], body[6][1], z0+body[6][1]/yMax*dZ],
            [body[1][0], body[1][1], z0+body[1][1]/yMax*dZ],
        ]
        # neighbouring blocks
        neighbours = []
        # number of cells
        nCX = int(round(abs(body[6][0]-body[1][0])/dX))
        # nCY = int(round(abs(body[0][1]-body[1][1])/dY))
        # nCY1 = nCY
        # nCX2 = nCX
        nCells = [nCX2, nCX1, nCZ]
        # grading
        grading = [grX, grY, grZ]
        # create the block
        block6 = fvMesh.addBlock(vertices, neighbours, nCells, grading, name = "bread1")
        fvMesh.addEdge("arc", block6.retEXEZ0(), [(bodyArc[1][0], bodyArc[1][1], z0-bodyArc[1][1]/yMax*dZ)])
        fvMesh.addEdge("arc", block6.retEXEZE(), [(bodyArc[1][0], bodyArc[1][1], z0+bodyArc[1][1]/yMax*dZ)])
        # fvMesh.addEdge("arc", block6.retEY0ZE(), [(bodyArc[1][0], bodyArc[1][1], z0+bodyArc[1][1]/yMax*dZ)])
        # fvMesh.addEdge("arc", block7.retEXEZE(), [(xE4, yE4, z0+yE4/yMax*dZ)])


        
        #### 7
        # vertices
        vertices = [
            [body[4][0], body[4][1], z0-body[4][1]/yMax*dZ],
            [body[8][0], body[8][1], z0-body[8][1]/yMax*dZ],
            [body[7][0], body[7][1], z0-body[7][1]/yMax*dZ],
            [body[5][0], body[5][1], z0-body[5][1]/yMax*dZ],
            [body[4][0], body[4][1], z0+body[4][1]/yMax*dZ],
            [body[8][0], body[8][1], z0+body[8][1]/yMax*dZ],
            [body[7][0], body[7][1], z0+body[7][1]/yMax*dZ],
            [body[5][0], body[5][1], z0+body[5][1]/yMax*dZ],
        ]
        # neighbouring blocks
        neighbours = []
        # number of cells
        # nCX = int(round(abs(body[4][0]-body[8][0])/dX))
        # nCY = int(round(abs(body[0][1]-body[1][1])/dY))
        nCells = [nCX2, nCY1, nCZ]
        # grading
        grading = [grX, grY, grZ]
        # create the block
        block7 = fvMesh.addBlock(vertices, neighbours, nCells, grading, name = "bread1")
        
        #### 8
        # vertices
        vertices = [
            [body[13][0]  , body[13][1]   ,  z0-body[13][1]/yMax*dZ],
            [body[9][0]   , body[9][1]    ,  z0-body[9][1] /yMax*dZ],
            [body[10][0]  , body[10][1]   ,  z0-body[10][1]/yMax*dZ],
            [body[14][0]  , body[14][1]   ,  z0-body[14][1]/yMax*dZ],
            [body[13][0] ,  body[13][1]    , z0+body[13][1]/yMax*dZ],
            [body[9][0]  ,  body[9][1]     , z0+body[9][1] /yMax*dZ],
            [body[10][0] ,  body[10][1]    , z0+body[10][1]/yMax*dZ],
            [body[14][0] ,  body[14][1]    , z0+body[14][1]/yMax*dZ],
        ]
        # neighbouring blocks
        neighbours = []
        # number of cells
        # nCX = int(round(abs(body[4][0]-body[8][0])/dX))
        # nCY = int(round(abs(body[0][1]-body[1][1])/dY))
        nCells = [nCX1, nCY1, nCZ]
        # grading
        grading = [grX, grY, grZ]
        # create the block
        block8 = fvMesh.addBlock(vertices, neighbours, nCells, grading, name = "bread1")
        
        #### 9
        # vertices
        vertices = [
            [body[14][0]   , body[14][1]   ,   z0-body[14][1]/yMax*dZ],
            [body[10][0]   , body[10][1]   ,   z0-body[10][1]/yMax*dZ],
            [body[15][0]   , body[15][1]   ,   z0-body[15][1]/yMax*dZ],
            [body[16][0]   , body[16][1]   ,   z0-body[16][1]/yMax*dZ],
            [body[14][0]   , body[14][1]   ,   z0+body[14][1]/yMax*dZ],
            [body[10][0]   , body[10][1]   ,   z0+body[10][1]/yMax*dZ],
            [body[15][0]   , body[15][1]   ,   z0+body[15][1]/yMax*dZ],
            [body[16][0]   , body[16][1]   ,   z0+body[16][1]/yMax*dZ],
        ]  
        # neighbouring blocks
        neighbours = []
        # number of cells
        # nCX = int(round(abs(body[4][0]-body[8][0])/dX))
        # nCY = int(round(abs(body[0][1]-body[1][1])/dY))
        nCells = [nCX1, nCX2, nCZ]
        # grading
        grading = [grX, grY, grZ]
        # create the block
        block9 = fvMesh.addBlock(vertices, neighbours, nCells, grading, name = "bread1")
        fvMesh.addEdge("arc", block9.retEYEZ0(), [(bodyArc[3][0], bodyArc[3][1], z0-bodyArc[3][1]/yMax*dZ)])
        fvMesh.addEdge("arc", block9.retEYEZE(), [(bodyArc[3][0], bodyArc[3][1], z0+bodyArc[3][1]/yMax*dZ)])
    
        #### 10
        # vertices
        vertices = [
            [body[10][0]   , body[10][1]   ,   z0-body[10][1]/yMax*dZ],
            [body[11][0]   , body[11][1]   ,   z0-body[11][1]/yMax*dZ],
            [body[12][0]   , body[12][1]   ,   z0-body[12][1]/yMax*dZ],
            [body[15][0]   , body[15][1]   ,   z0-body[15][1]/yMax*dZ],
            [body[10][0]   , body[10][1]   ,   z0+body[10][1]/yMax*dZ],
            [body[11][0]   , body[11][1]   ,   z0+body[11][1]/yMax*dZ],
            [body[12][0]   , body[12][1]   ,   z0+body[12][1]/yMax*dZ],
            [body[15][0]   , body[15][1]   ,   z0+body[15][1]/yMax*dZ],
        ]  
        # neighbouring blocks
        neighbours = []
        # number of cells
        # nCX = int(round(abs(body[4][0]-body[8][0])/dX))
        # nCY = int(round(abs(body[0][1]-body[1][1])/dY))
        nCells = [nCY2, nCX2, nCZ]
        # grading
        grading = [grX, grY, grZ]
        # create the block
        block10 = fvMesh.addBlock(vertices, neighbours, nCells, grading, name = "bread1")
        
        fvMesh.addEdge("arc", block10.retEYEZ0(), [(bodyArc[2][0], bodyArc[2][1], z0-bodyArc[2][1]/yMax*dZ)])
        fvMesh.addEdge("arc", block10.retEYEZE(), [(bodyArc[2][0], bodyArc[2][1], z0+bodyArc[2][1]/yMax*dZ)])
        
        #### 11
        # vertices
        vertices = [
            [body[17][0]   , body[17][1]   ,   z0-body[17][1]/yMax*dZ],
            [body[13][0]   , body[13][1]   ,   z0-body[13][1]/yMax*dZ],
            [body[14][0]   , body[14][1]   ,   z0-body[14][1]/yMax*dZ],
            [body[16][0]   , body[16][1]   ,   z0-body[16][1]/yMax*dZ],
            [body[17][0]   , body[17][1]   ,   z0+body[17][1]/yMax*dZ],
            [body[13][0]   , body[13][1]   ,   z0+body[13][1]/yMax*dZ],
            [body[14][0]   , body[14][1]   ,   z0+body[14][1]/yMax*dZ],
            [body[16][0]   , body[16][1]   ,   z0+body[16][1]/yMax*dZ],
        ]  
        # neighbouring blocks
        neighbours = []
        # number of cells
        # nCX = int(round(abs(body[4][0]-body[8][0])/dX))
        # nCY = int(round(abs(body[0][1]-body[1][1])/dY))
        nCells = [nCX2, nCY1, nCZ]
        # grading
        grading = [grX, grY, grZ]
        # create the block
        block11 = fvMesh.addBlock(vertices, neighbours, nCells, grading, name = "bread1")
        
        bottom = list()
        bottom.append(block11.retFYZ0())
        fvMesh.addPatch("bottom", "patch", bottom)
        
        sides = list()
        sides.append(block9.retFXZE())
        sides.append(block10.retFXZE())
        sides.append(block3.retFXZE())
        sides.append(block5.retFYZE())
        sides.append(block6.retFYZE())
        sides.append(block7.retFYZE())
        fvMesh.addPatch("sides", "patch", sides)
        
        wedgeZ0 = list()
        for block in fvMesh.blocks:
            wedgeZ0.append(block.retFXY0())

        fvMesh.addPatch("wedgeZ0", "wedge", wedgeZ0)
        wedgeZE = list()
        for block in fvMesh.blocks:
            wedgeZE.append(block.retFXYE())

        fvMesh.addPatch("wedgeZE", "wedge", wedgeZE)
        
        ### WRITE ###
        fvMesh.writeBMD("%s/system/" % baseCase.dir)

    else:
        raise ValueError('Dough arc length cannot be 0.')

        
def prep2DMeshSphereOGrid(obloukL, rLoaf, hLoaf, x0, y0, z0, dA, dX, dY, dZ, grX, grY, grZ, baseCase,
                          coreFX=0.55, coreFY=0.45, splitAng=45, grWall="0.25", nPointsForEdge=40):
    """
    Four block O-grid mesh of an axi-symmetric (nearly) spherical dough wedge.

    The call signature is the same as the one of prep2DMeshNic and
    prep2DMeshZhang, so the function can be used as their drop-in replacement:

        prep2DMeshSphereOGrid(arcL, rLoaf, hLoaf, x0, y0, z0, dA, dX, dY, dZ, grX, grY, grZ, baseCase)

    Geometry
    --------
    The dough is the body of revolution of a half ellipse around the x axis
    (x -- loaf axis, y -- radial coordinate, wedge of wAng degrees around x):

        (x / aX)**2 + (y / aR)**2 = 1,   y >= 0,   aX = hLoaf/2,  aR = rLoaf

    For hLoaf = 2 rLoaf the dough is an exact sphere of radius rLoaf. The free
    surface then meets the axis perpendicularly, which is what keeps the mesh
    below free of the thin sliver cells that the filleted outlines of
    prep2DMeshNic and prep2DMeshZhang produce at both ends of the loaf
    (obloukL is kept in the signature only for compatibility; the smooth
    surface preserves the radius at the equator, the height and the end points
    of the loaf -- the maximum deviation from the filleted outline is about
    1 per cent of rLoaf for the standard parameters).

    Blocks
    ------
    Four hexahedra, as sketched: one block sitting on the axis (the axis forms
    one of its faces) and three blocks wrapping around it towards the free
    surface. The free surface is split into three parts -- both ends of the
    loaf and the equator region -- separated by straight lines running through
    the corners of the central block:

            --------------------------------------   y = cy
            |  endL  |     mid      |   endR   |   walls -> "sides"
            |        |--------------|          |
            |        |     core     |          |   y = 0 -> axis (empty)
            --------------------------------------

    Parameters
    ----------
    coreFX      : half width of the central block as a fraction of aX
    coreFY      : height of the central block as a fraction of aR
    splitAng    : [deg] polar angle where the wall blocks meet the surface
    grWall      : grading in the wall normal direction of the wall blocks
                  (grWall < 1 shrinks the cells towards the crust, where the
                  gradients of temperature and volume fractions are largest)
    nPointsForEdge : number of points of the polyLines describing the surface
    """
    wAng = 5
    # -- preparation of the blockMeshDictFile for geometry generation
    yMax = dZ/math.atan(wAng/180*math.pi*0.5)                   # -- yMax from wedge angle
    fvMesh = mesh()                                             # -- create mesh
    nCZ = 1                                                     # -- wedge

    # -- semi-axes of the ellipse giving the outline of the dough
    aX = 0.5*hLoaf
    aR = rLoaf
    if aX <= 0 or aR <= 0:
        raise ValueError('Loaf dimensions must be positive.')
    if not 0 < coreFX < 1 or not 0 < coreFY < 1:
        raise ValueError('coreFX and coreFY must lie in interval (0, 1).')
    splitAng = min(max(float(splitAng), 5.0), 85.0)

    cx = coreFX*aX                                              # -- half width of the central block
    cy = coreFY*aR                                              # -- height of the central block

    def surfPt(tDeg):
        """ -- point on the free surface given by the polar angle tDeg """
        t = math.radians(tDeg)
        return [aX*math.cos(t), aR*math.sin(t)]

    def arcPts(t0, t1):
        """ -- points on the free surface between the angles t0 and t1 """
        return [surfPt(t) for t in np.linspace(t0, t1, int(nPointsForEdge))]

    def arcLen(t0, t1):
        """ -- length of the free surface between the angles t0 and t1 """
        pts = arcPts(t0, t1)
        return sum(math.hypot(pts[i+1][0] - pts[i][0], pts[i+1][1] - pts[i][1])
                   for i in range(len(pts) - 1))

    def proj(p, side):
        """ -- projection of a 2D point into the lower (side = -1) or upper wedge plane """
        return [p[0], p[1], z0 + side*p[1]/yMax*dZ]

    def addBlock2D(poly, nCells, grading):
        """ -- extrusion of a 2D polygon (counter-clockwise) into a wedge block """
        area2 = sum(poly[i][0]*poly[(i+1) % 4][1] - poly[(i+1) % 4][0]*poly[i][1]
                    for i in range(4))
        if area2 <= 0:
            raise ValueError('Corners of the block are not ordered counter-clockwise: %s' % str(poly))
        vertices = [proj(p, -1) for p in poly] + [proj(p, 1) for p in poly]
        return fvMesh.addBlock(vertices, [], nCells, grading, name = "bread1")

    def addWallEdge(blk, pts):
        """ -- prescribes the free surface (edge between the 3rd and 4th vertex) in both wedge planes """
        fvMesh.addEdge("polyLine", [blk.indices[2], blk.indices[3]], [proj(p, -1) for p in pts])
        fvMesh.addEdge("polyLine", [blk.indices[6], blk.indices[7]], [proj(p,  1) for p in pts])

    # -- corner points of the blocks
    pAxR = surfPt(0.0)                                          # -- surface crossing the axis, right end
    pAxL = surfPt(180.0)                                        # -- surface crossing the axis, left end
    pSurR = surfPt(splitAng)                                    # -- end of the equator block, right
    pSurL = surfPt(180 - splitAng)                              # -- end of the equator block, left
    lAx = aX - cx                                               # -- length of the block face on the axis
    lSplR = math.hypot(pSurR[0] - cx, pSurR[1] - cy)             # -- length of the right split line
    lSplL = math.hypot(pSurL[0] + cx, pSurL[1] - cy)             # -- length of the left split line

    # -- numbers of cells, coupled between the blocks so that every face shared
    #    by two blocks is divided into the same number of faces:
    #       central block  : [nTan, nCore]   equator block : [nTan, nWall]
    #    both end blocks   : [nCore, nWall]
    nTan  = int(round(0.5*(arcLen(splitAng, 180 - splitAng) + 2*cx)/dX))            # -- along the free surface
    nCore = int(round(0.5*(cy + 0.5*(arcLen(0, splitAng) + arcLen(180 - splitAng, 180)))/dY))  # -- along the central block
    nWall = int(round(0.5*((aR - cy) + 0.5*(lAx + 0.5*(lSplR + lSplL)))/dY))         # -- in the wall normal direction

    #### 1 -- central block sitting on the axis
    # vertices
    poly = [
        [-cx,  0],
        [ cx,  0],
        [ cx, cy],
        [-cx, cy],
    ]
    # number of cells
    nCells = [nTan, nCore, nCZ]
    # grading
    grading = [grX, grY, grZ]
    # create the block
    core = addBlock2D(poly, nCells, grading)

    #### 2 -- block covering the equator of the dough
    # vertices
    poly = [
        [-cx, cy],
        [ cx, cy],
        pSurR,
        pSurL,
    ]
    # number of cells -- i along the surface, j towards the surface
    nCells = [nTan, nWall, nCZ]
    # grading
    grading = [grX, grWall, grZ]
    # create the block
    mid = addBlock2D(poly, nCells, grading)
    addWallEdge(mid, arcPts(splitAng, 180 - splitAng))

    #### 3 -- block wrapping the right end of the dough
    # vertices
    poly = [
        [ cx, cy],
        [ cx,  0],
        pAxR,
        pSurR,
    ]
    # number of cells -- i along the central block, j towards the surface
    nCells = [nCore, nWall, nCZ]
    # grading
    grading = [grX, grWall, grZ]
    # create the block
    endR = addBlock2D(poly, nCells, grading)
    addWallEdge(endR, arcPts(0.0, splitAng))

    #### 4 -- block wrapping the left end of the dough
    # vertices
    poly = [
        [-cx,  0],
        [-cx, cy],
        pSurL,
        pAxL,
    ]
    # number of cells -- i along the central block, j towards the surface
    nCells = [nCore, nWall, nCZ]
    # grading
    grading = [grX, grWall, grZ]
    # create the block
    endL = addBlock2D(poly, nCells, grading)
    addWallEdge(endL, arcPts(180 - splitAng, 180.0))

    #### PATCHES
    # -- free surface of the dough
    sides = list()
    sides.append(mid.retFXZE())
    sides.append(endR.retFXZE())
    sides.append(endL.retFXZE())
    fvMesh.addPatch("sides", "patch", sides)

    # -- wedge planes
    wedgeZ0 = list()
    for block in fvMesh.blocks:
        wedgeZ0.append(block.retFXY0())
    fvMesh.addPatch("wedgeZ0", "wedge", wedgeZ0)
    # fvMesh.addPatch("wedgeZ0", "empty", wedgeZ0)

    wedgeZE = list()
    for block in fvMesh.blocks:
        wedgeZE.append(block.retFXYE())
    fvMesh.addPatch("wedgeZE", "wedge", wedgeZE)
    # fvMesh.addPatch("wedgeZE", "empty", wedgeZE)

    ### WRITE ###
    fvMesh.writeBMD("%s/system/" % baseCase.dir)


def prep2DMeshCylinderOGrid(obloukL, rLoaf, hLoaf, x0, y0, z0, dA, dX, dY, dZ, grX, grY, grZ, baseCase,
                            coreFX=0.55, coreFY=0.45, splitAng=45, grWall="0.2", nPointsForEdge=40,
                            aspect=1.0, dz=None):
    """
    Four block O-grid plane mesh of a cylindrical dough (cross-section of an
    infinitely long cylinder).

    The call signature is the same as the one of prep2DMeshSphereOGrid, so the
    function can be used as its drop-in replacement:

        prep2DMeshCylinderOGrid(arcL, rLoaf, hLoaf, x0, y0, z0, dA, dX, dY, dZ, grX, grY, grZ, baseCase)

    Geometry
    --------
    In contrast to prep2DMeshSphereOGrid, no wedge is generated -- the mesh is a
    plane mesh, one cell thick in z, covering the upper half of a circle of
    radius rLoaf (an ellipse of semi-axes aX and aR for aspect different from
    one),

        (x / aX)**2 + (y / aR)**2 <= 1,   y >= 0,   aR = rLoaf,  aX = aspect*aR,

    which is the cross-section of an infinitely long cylinder with its axis
    perpendicular to the x-y plane. The line y = 0 here takes the role of the
    axis of the wedge: it is the axis of symmetry of the cylinder and is meshed
    as a symmetryPatch, so that the same half of the dough is meshed as in the
    wedge case and the results can be compared one to one. Since the circle
    meets the line y = 0 perpendicularly, the mesh is again free of the thin
    sliver cells of the filleted outlines (obloukL and hLoaf are kept in the
    signature only for compatibility, the radius of the cylinder is rLoaf).

    Blocks
    ------
    Four hexahedra, the same splitting as in prep2DMeshSphereOGrid -- one block
    sitting on the line of symmetry and three blocks wrapping around it towards
    the free surface:

            --------------------------------------   y = cy
            |  endL  |     mid      |   endR   |   walls -> "sides"
            |        |--------------|          |
            |        |     core     |          |   y = 0 -> axis of symmetry
            --------------------------------------

    Patches
    -------
    sides      -- the free surface of the dough (the circumference),
    symmetryP  -- the line of symmetry y = 0 (type symmetry),
    wedgeZ0    -- the plane of the mesh closer to z0, type empty,
    wedgeZE    -- the plane of the mesh further from z0, type empty,
    where the names of the empty planes are kept from the wedge cases because
    the base case dictionaries (0.org/*) already expect them.

    Parameters
    ----------
    coreFX      : half width of the central block as a fraction of aX
    coreFY      : height of the central block as a fraction of aR
    splitAng    : [deg] polar angle where the wall blocks meet the surface
    grWall      : grading in the wall normal direction of the wall blocks
                  (grWall < 1 shrinks the cells towards the crust, where the
                  gradients of temperature and volume fractions are largest)
    nPointsForEdge : number of points of the polyLines describing the surface
    aspect      : ratio aX/aR of the semi-axes of the cross-section
    dz          : [m] thickness of the plane mesh, one cell, dZ by default
    """
    fvMesh = mesh()                                             # -- create mesh
    nCZ = 1                                                     # -- plane mesh

    if dz is None:
        dz = dZ                                                 # -- thickness of the plane mesh

    # -- semi-axes of the ellipse giving the outline of the dough
    aR = rLoaf                                                  # -- radius of the cylinder
    aX = aspect*aR                                              # -- half width of the cylinder
    if aX <= 0 or aR <= 0:
        raise ValueError('Cylinder dimensions must be positive.')
    if not 0 < coreFX < 1 or not 0 < coreFY < 1:
        raise ValueError('coreFX and coreFY must lie in interval (0, 1).')
    splitAng = min(max(float(splitAng), 5.0), 85.0)

    cx = coreFX*aX                                              # -- half width of the central block
    cy = coreFY*aR                                              # -- height of the central block

    def surfPt(tDeg):
        """ -- point on the free surface given by the polar angle tDeg """
        t = math.radians(tDeg)
        return [aX*math.cos(t), aR*math.sin(t)]

    def arcPts(t0, t1):
        """ -- points on the free surface between the angles t0 and t1 """
        return [surfPt(t) for t in np.linspace(t0, t1, int(nPointsForEdge))]

    def arcLen(t0, t1):
        """ -- length of the free surface between the angles t0 and t1 """
        pts = arcPts(t0, t1)
        return sum(math.hypot(pts[i+1][0] - pts[i][0], pts[i+1][1] - pts[i][1])
                   for i in range(len(pts) - 1))

    def proj(p, side):
        """ -- extrusion of a 2D point into the plane closer (side = -1) or further (side = 1) from z0 """
        return [p[0], p[1], z0 + side*0.5*dz]

    def addBlock2D(poly, nCells, grading):
        """ -- extrusion of a 2D polygon (counter-clockwise) into a block of the plane mesh """
        area2 = sum(poly[i][0]*poly[(i+1) % 4][1] - poly[(i+1) % 4][0]*poly[i][1]
                    for i in range(4))
        if area2 <= 0:
            raise ValueError('Corners of the block are not ordered counter-clockwise: %s' % str(poly))
        vertices = [proj(p, -1) for p in poly] + [proj(p, 1) for p in poly]
        return fvMesh.addBlock(vertices, [], nCells, grading, name = "bread1")

    def addWallEdge(blk, pts):
        """ -- prescribes the free surface (edge between the 3rd and 4th vertex) in both planes """
        fvMesh.addEdge("polyLine", [blk.indices[2], blk.indices[3]], [proj(p, -1) for p in pts])
        fvMesh.addEdge("polyLine", [blk.indices[6], blk.indices[7]], [proj(p,  1) for p in pts])

    # -- corner points of the blocks
    pAxR = surfPt(0.0)                                          # -- surface crossing the line of symmetry, right end
    pAxL = surfPt(180.0)                                        # -- surface crossing the line of symmetry, left end
    pSurR = surfPt(splitAng)                                    # -- end of the mid block, right
    pSurL = surfPt(180 - splitAng)                              # -- end of the mid block, left
    lAx = aX - cx                                               # -- length of the block face on the line of symmetry
    lSplR = math.hypot(pSurR[0] - cx, pSurR[1] - cy)             # -- length of the right split line
    lSplL = math.hypot(pSurL[0] + cx, pSurL[1] - cy)             # -- length of the left split line

    # -- numbers of cells, coupled between the blocks so that every face shared
    #    by two blocks is divided into the same number of faces:
    #       central block  : [nTan, nCore]   mid block : [nTan, nWall]
    #    both end blocks   : [nCore, nWall]
    nTan  = int(round(0.5*(arcLen(splitAng, 180 - splitAng) + 2*cx)/dX))           # -- along the free surface
    nCore = int(round(0.5*(cy + 0.5*(arcLen(0, splitAng) + arcLen(180 - splitAng, 180)))/dY))  # -- along the central block
    nWall = int(round(0.5*((aR - cy) + 0.5*(lAx + 0.5*(lSplR + lSplL)))/dY))        # -- in the wall normal direction

    #### 1 -- central block sitting on the line of symmetry
    # vertices
    poly = [
        [-cx,  0],
        [ cx,  0],
        [ cx, cy],
        [-cx, cy],
    ]
    # number of cells
    nCells = [nTan, nCore, nCZ]
    # grading
    grading = [grX, grY, grZ]
    # create the block
    core = addBlock2D(poly, nCells, grading)

    #### 2 -- block covering the top of the dough
    # vertices
    poly = [
        [-cx, cy],
        [ cx, cy],
        pSurR,
        pSurL,
    ]
    # number of cells -- i along the surface, j towards the surface
    nCells = [nTan, nWall, nCZ]
    # grading
    grading = [grX, grWall, grZ]
    # create the block
    mid = addBlock2D(poly, nCells, grading)
    addWallEdge(mid, arcPts(splitAng, 180 - splitAng))

    #### 3 -- block wrapping the right end of the dough
    # vertices
    poly = [
        [ cx, cy],
        [ cx,  0],
        pAxR,
        pSurR,
    ]
    # number of cells -- i along the central block, j towards the surface
    nCells = [nCore, nWall, nCZ]
    # grading
    grading = [grX, grWall, grZ]
    # create the block
    endR = addBlock2D(poly, nCells, grading)
    addWallEdge(endR, arcPts(0.0, splitAng))

    #### 4 -- block wrapping the left end of the dough
    # vertices
    poly = [
        [-cx,  0],
        [-cx, cy],
        pSurL,
        pAxL,
    ]
    # number of cells -- i along the central block, j towards the surface
    nCells = [nCore, nWall, nCZ]
    # grading
    grading = [grX, grWall, grZ]
    # create the block
    endL = addBlock2D(poly, nCells, grading)
    addWallEdge(endL, arcPts(180 - splitAng, 180.0))

    #### PATCHES
    # -- free surface of the dough
    sides = list()
    sides.append(mid.retFXZE())
    sides.append(endR.retFXZE())
    sides.append(endL.retFXZE())
    fvMesh.addPatch("sides", "patch", sides)

    # -- axis of symmetry of the cylinder, in the role of the axis of the wedge
    symmetry = list()
    symmetry.append(core.retFXZ0())
    symmetry.append(endR.retFYZE())
    symmetry.append(endL.retFYZ0())
    fvMesh.addPatch("symmetryP", "symmetry", symmetry)

    # -- planes of the plane mesh
    wedgeZ0 = list()
    for block in fvMesh.blocks:
        wedgeZ0.append(block.retFXY0())
    fvMesh.addPatch("wedgeZ0", "empty", wedgeZ0)

    wedgeZE = list()
    for block in fvMesh.blocks:
        wedgeZE.append(block.retFXYE())
    fvMesh.addPatch("wedgeZE", "empty", wedgeZE)

    ### WRITE ###
    fvMesh.writeBMD("%s/system/" % baseCase.dir)
