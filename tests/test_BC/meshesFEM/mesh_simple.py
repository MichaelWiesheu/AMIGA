import os
import sys
import gmsh

if __name__ == "__main__":
    gmsh.initialize()
    args = sys.argv[1:]
    
    if len(args) > 0:
        gmsh.open(args[0])
        fileName = os.path.splitext(args[0])[0]
    else:
        raise Exception("Supply filname of geoemtry")

    if "-meshSize" in args:
        ind = args.index("-meshSize")
        meshSize = float(args[ind + 1])
    else:
        meshSize = 0.1
    
    gmsh.option.setNumber("Mesh.CharacteristicLengthMin", meshSize*0.8)
    gmsh.option.setNumber("Mesh.CharacteristicLengthMax", meshSize*1.2)

    #gmsh.option.setNumber("Mesh.ElementOrder", 2)
    #gmsh.option.setNumber("Mesh.SecondOrderLinear", 1)
    gmsh.model.mesh.generate()

    if "-order" in args:
        ind = args.index("-order")
        order = int(args[ind + 1])
        gmsh.model.mesh.setOrder(order)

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
