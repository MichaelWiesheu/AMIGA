# -----------------------------------------------------------------------------
#
#  Convert IGS file to triangular mesh with gmsh
#
# -----------------------------------------------------------------------------
# Usage:
# igs2gmsh igsFile.igs
# igs2gmsh igsFile.igs -outputFile geo.m -hInner 0.1 -hOuter 5 -nopopup
#
# Optional arguments:
#   hInner:         inner mesh size
#   hOuter:         outer mesh size
#   rInner:         inner radius for inner mesh size
#   rOuter:         outer radius for outer mesh size
#   outputFile:     output file name
#   order:          mesh order
#   tolerance:      cleanup tolerance
#
# Optional flags:
#   nopopup:        do not show gmsh gui

import gmsh
import os
import sys
import math
import numpy as np
import scipy.io

if __name__ == "__main__":
    gmsh.initialize()
    args = sys.argv[1:]
    
    if len(args) > 0:
        gmsh.open(args[0])
        fileName = os.path.splitext(args[0])[0]
    else:
        raise Exception("Supply filname of geoemtry")

    physicalTags2Regions = scipy.io.loadmat(fileName + '.mat', simplify_cells=True)['regions']
    boundaryTag2PatchSide = scipy.io.loadmat(fileName + '.mat', simplify_cells=True)['boundaries']

    # tweak tolerance
    if "-tolerance" in args:
        ind = args.index("-tolerance")
        tolerance = float(args[ind + 1])
    else:
        tolerance = 1e-7

    gmsh.model.occ.healShapes(tolerance=tolerance)

    physicalTag = 0
    rInner = math.inf
    rOuter = 0
    # add physical groups for regions
    for tagName in physicalTags2Regions:
        physicalTag += 1
        patches = np.array(physicalTags2Regions[tagName]).reshape(-1)
        gmsh.model.addPhysicalGroup(2, patches, physicalTag, tagName)
        # find min and max radii for local refinement
        for patch in patches:
            bxmin, bymin, bzmin, bxmax, bymax, bzmax = gmsh.model.getBoundingBox(2, int(patch))
            rInner = min(rInner, math.sqrt(bxmin**2 + bymin**2 + bzmin**2))
            rOuter = max(rOuter, math.sqrt(bxmax**2 + bymax**2 + bzmax**2))

    if "-rInner" in args:
        ind = args.index("-rInner")
        rInner = float(args[ind + 1])
        
    if "-rOuter" in args:
        ind = args.index("-rOuter")
        rOuter = float(args[ind + 1])

    # add physical groups for boundaries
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

    # meshing
    def meshSizeCallback(dim, tag, x, y, z, lc):
        x0 = 0.0
        y0 = 0.0
        r = math.sqrt((x - x0) ** 2 + (y - y0) ** 2)
        # normalized radial position
        t = (r - rInner) / (rOuter - rInner)
        t = max(0.0, min(1.0, t))
        # linear transition of mesh size
        h = hInner + (hOuter - hInner) * t
        return h

    if "-hInner" in args:
        ind = args.index("-hInner")
        hInner = float(args[ind + 1])
    else:
        hInner = max(1e-6, rInner/60)
        print("hInner automatically set to: ", hInner)

    if "-hOuter" in args:
        ind = args.index("-hOuter")
        hOuter = float(args[ind + 1])
    else:
        hOuter = max(1e-6, rOuter/60)
        print("hOuter automatically set to: ", hOuter)

    gmsh.model.mesh.setSizeCallback(meshSizeCallback)
    gmsh.model.mesh.generate()
    if "-order" in args:
        ind = args.index("-order")
        order = int(args[ind + 1])
        gmsh.model.mesh.setOrder(order)

    # Lazy cleanup
    gmsh.option.setNumber('Geometry.Tolerance', tolerance)
    gmsh.model.mesh.removeDuplicateNodes()
    gmsh.model.mesh.reclassifyNodes()
    gmsh.model.mesh.renumberNodes()
    gmsh.model.mesh.renumberElements()

    # save mesh file
    if "-outputFile" in args:
        ind = args.index("-outputFile")
        outputFile = args[ind + 1]
    else:
        outputFile = fileName+'.msh'

    gmsh.write(outputFile)
    
    # launch GUI if wanted
    if '-nopopup' not in args:
        gmsh.fltk.run()

    gmsh.clear()
    gmsh.finalize()




