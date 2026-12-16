
% Rotor.exportIGES2D("Filename", "Rotor_05_lin.igs");
% 
% boundaries = boundariesRotor;
% regions = regionsRotor;
% 
% save("Rotor_05_lin.mat", "boundaries", "regions");
% 
% Stator.exportIGES2D("Filename", "Stator_05_lin.igs");
% 
% boundaries = boundariesStator;
% regions = regionsStator;
% 
% save("Stator_05_lin.mat", "boundaries", "regions");

% python3 igs2gmsh.py Rotor_05_lin.igs -hInner 0.5 -hOuter 20 -order 1 -rInner 0 -rOuter 30 -outputFile Rotor_05_lin_deg1.msh
% python3 igs2gmsh.py Stator_05_lin.igs -hInner 0.5 -hOuter 20 -order 2 -rInner 0 -rOuter 30 -outputFile Stator_05_lin_deg2.msh