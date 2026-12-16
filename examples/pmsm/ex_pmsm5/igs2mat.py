# -----------------------------------------------------------------------------
#
#  Get low order mesh from IGA patches
#
# -----------------------------------------------------------------------------

import gmsh
import os
import re
import sys
import math
import numpy as np
import scipy.io

if __name__ == "__main__":
    gmsh.initialize()
    
    if len(sys.argv) > 1:
        gmsh.open(sys.argv[1])
        fileName = os.path.splitext(sys.argv[1])[0]
    else:
        raise Exception("Supply filname of geoemtry")

    if len(sys.argv) > 2:
        meshSize = float(sys.argv[2])
    else:
        meshSize = 1.0

    physicalTags2Regions = scipy.io.loadmat(fileName + '.mat', simplify_cells=True)['regions']
    boundaryTag2PatchSide = scipy.io.loadmat(fileName + '.mat', simplify_cells=True)['boundaries']

    # tweak tolerance
    gmsh.model.occ.healShapes(tolerance=1e-5)

    physicalTag = 0
    for tagName in physicalTags2Regions:
        physicalTag += 1
        patches = np.array(physicalTags2Regions[tagName]).reshape(-1)
        gmsh.model.addPhysicalGroup(2, patches, physicalTag, tagName)

    for bndName in boundaryTag2PatchSide:
        physicalTag += 1
        bndTags = []
        patches = np.array(boundaryTag2PatchSide[bndName]['patches']).reshape(-1)
        sides = np.array(boundaryTag2PatchSide[bndName]['sides']).reshape(-1)

        for patchSide in zip(patches, sides):
            boundary_edges = gmsh.model.getBoundary([(2, patchSide[0])], oriented=False)
            Matlab2GmshMap = [0,2,1,3]
            bndTags.append(boundary_edges[Matlab2GmshMap[patchSide[1]-1]][1])
        gmsh.model.addPhysicalGroup(1, bndTags, physicalTag, bndName)
        #entities = gmsh.model.getEntitiesForPhysicalGroup(1, physicalTag)
        #if bndName == 'Coupling':
        #   for line in entities:
        #       gmsh.model.mesh.setSize([(1,line)], meshSize*0.01)
        #       print(physicalTag)

    # meshing
    gmsh.option.setNumber("Mesh.CharacteristicLengthMin", meshSize*0.8)
    gmsh.option.setNumber("Mesh.CharacteristicLengthMax", meshSize*1.2)
    gmsh.model.mesh.generate()

    # Lazy cleanup
    gmsh.option.setNumber('Geometry.Tolerance',1e-7)
    gmsh.model.mesh.removeDuplicateNodes()
    gmsh.model.mesh.reclassifyNodes()
    gmsh.model.mesh.renumberNodes()
    gmsh.model.mesh.renumberElements()

    # Store mesh
    gmsh.write(fileName+'.m')
    gmsh.write(fileName + '.msh')
    
    # Launch the GUI to see the model:
    if '-nopopup' not in sys.argv:
        gmsh.fltk.run()
    
    # We can use this to clear all the model data:
    gmsh.clear()
    gmsh.finalize()
    
