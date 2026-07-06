

import gmsh
gmsh.initialize()
gmsh.open("afm_st.geo")
gmsh.model.mesh.generate()
gmsh.fltk.run()
gmsh.write('afm_st.m')
