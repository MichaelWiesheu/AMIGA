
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

    gmsh.initialize()
    gmsh.open(args[0])

    if "-tolerance" in args:
        ind = args.index("-tolerance")
        tolerance = float(args[ind + 1])
    else:
        tolerance = 1e-7

    gmsh.model.occ.healShapes(tolerance=tolerance)

    physicalTag = 0
    if "-rmin" in args:
        ind = args.index("-rmin")
        rmin = float(args[ind + 1])
    else:
        rmin = 0
        print("hInner automatically set to: ", rmin)

    if "-rmax" in args:
        ind = args.index("-rmax")
        rmax = float(args[ind + 1])
    else:
        rmax = 1
        print("rmax automatically set to: ", rmax)

    # meshing
    def meshSizeCallback(dim, tag, x, y, z, lc):
        x0 = 0.0
        y0 = 0.0
        r = math.sqrt((x - x0) ** 2 + (y - y0) ** 2)
        # normalized radial position
        t = (r - rmin) / (rmax - rmin)
        t = max(0.0, min(1.0, t))
        # linear transition of mesh size
        h = hInner + (hOuter - hInner) * t
        return h

    if "-hInner" in args:
        ind = args.index("-hInner")
        hInner = float(args[ind + 1])
    else:
        hInner = max(1e-6, rmin/60)
        print("hInner automatically set to: ", hInner)

    if "-hOuter" in args:
        ind = args.index("-hOuter")
        hOuter = float(args[ind + 1])
    else:
        hOuter = max(1e-6, rmax/60)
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
        outputFile = fileName+'.m'

    gmsh.write(outputFile)
    
    # launch GUI if wanted
    if '-nopopup' not in args:
        gmsh.fltk.run()

    gmsh.clear()
    gmsh.finalize()




