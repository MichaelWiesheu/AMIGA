

import gmsh
gmsh.initialize()
gmsh.open("afm.geo")
gmsh.model.mesh.generate()
gmsh.fltk.run()
gmsh.write('afm.m')
