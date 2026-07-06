

import gmsh
gmsh.initialize()
gmsh.open("afm_rt.geo")
gmsh.model.mesh.generate()
gmsh.fltk.run()
gmsh.write('afm_rt.m')
