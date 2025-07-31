clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../"))

%% Geometry
% Create any NURBS geometry
[srfStator, regions, boundaries, paramsStator] = GEO_DISstator_2(preview=false, Symmetry=1, HY=12e-3, SRO=85e-3);
% [srfStator, regions, boundaries, paramsStator] = GEO_CONstator_1(preview=false, LumpWindings=false, Symmetry=1);
% [srfStator, regions, boundaries, paramsStator] = GEO_DISstator_1("preview", true, ...
%     "Symmetry", 6, "SLOTS", 36, ...
%     "HSO", 0.64e-3, "HY", 8.25e-3, ...
%     "RAG", 44.5e-3, "SRI", 45e-3, "SRO", 67.5e-3, ...
%     "SR1", 1.2e-3, "WSO", 2.3e-3, "WT", 4e-3, "LumpWindings", false);

%% 
% Load geometry with the concrete regions and boundaries
Region = IGA_RegionMagnetic([1,1], [1,1]);
Region.importSurface(srfStator, regions, boundaries);

%% Export
% Export the NURBS surface to IGES. GMSH expects a 2D surface
% representaion. Others (like JMAG) expect a 1D boundary representation.
% Use the exportIGES1D in this case. GMSH works with millimeters (instead of meters as here)
% but I like to keep the scaling at 1 and rather scale when importing again
Region.exportIGES2D("Filename", "MyStator.igs", "Scaling", 1);

% also save the regions and boundaries as they are needed for the import.
% NOTE: these must be called "regions" and "boundaries" as the import
% script expects these names
save("MyStator.mat", "regions", "boundaries")

%%
% For the import to GMSH, you need python with the gmsh package installed
% now run the script igs2mat in python, e.g via the console:
%
% python3 igs2mat.py MyStator.igs
%
% You should see GMSH and the meshed IGS file. This will be saved to a 
% .m-file once you close GMSH. An additional parameter can be passed to
% the script to specify the mesh size but that is all there is for now. If
% you want any more specific meshing options, like local refinement, you
% can meddle with the python script yourself