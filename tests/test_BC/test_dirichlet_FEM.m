clear all; close all; clc

restoredefaultpath
addpath(genpath("../../"));

%% Analytic Function:
% u_analytic = @(x, y) (-x-y).*(x-y);
% rhs = @(x,y) -ones(size(x)) * 0;
u_analytic = @(x, y) x.^3 + y.^3;
rhs = @(x,y) -6*x- 6*y;

%% First order test

meshNames = ["disc1_01.msh", "disc1_02.msh", "disc1_03.msh", "disc1_04.msh", "disc1_05.msh"];

L2Err = zeros(1, numel(meshNames));
dofs = zeros(1, numel(meshNames));

for iMeshes = 1:numel(meshNames)
    Region1 = FEM_RegionMagnetic(0.5);
    Region1.importSurface("meshesFEM/" + meshNames(iMeshes));

    Air = MAT_Air(Region1, 1);
    Air.Mu0 = 1;

    Region1.resetBoundaryConditions()
    BCin = FEM_BCdirichlet(Region1, 1, Value=u_analytic);
    BCout = FEM_BCdirichlet(Region1, 2, Value=u_analytic);

    Exc = EXC(Air, 1);
    Exc.setValue(rhs);

    Region1.solveStatic();

    L2Err(iMeshes) = int_L2(Air.Space, Air.Mesh, Region1.Solution.Values, u_analytic);
    dofs(iMeshes) = Region1.NumberDOF;
end

% Region1.plotScalar("MagneticVectorPotential")
% hold on
% r1 = 0.5;
% r2 = 1;
% [X,Y] = meshgrid(linspace(r1,r2,100), deg2rad(linspace(0,90*2,100)));
% [Y,X] = pol2cart(Y,X);
% hold on
% Z = u_analytic(X, Y);
% surf(X, Y, Z, "EdgeColor", "red")
% % shading interp
% title("Analytic vs numerical solution")
% legend(["Numerical", "Analytical"]);

% figure(4)
% plot(dofs, L2Err)
% 
% set(gca, 'YScale', 'log')
% set(gca, 'XScale', 'log')

degreeEst = (log(L2Err(1:end-1)) - log(L2Err(2:end)))./(log(dofs(1:end-1)) - log(dofs(2:end)));

assert(L2Err(end) < 1.5e-3, 'Assure that L2 error is small');
assert(mean(degreeEst) < -1, 'We expect the 1st order mesh to roughly converge with order 1.')

%% Second order test

meshNames = ["disc2_01.msh", "disc2_02.msh", "disc2_03.msh", "disc2_04.msh", "disc2_05.msh"];

L2Err = zeros(1, numel(meshNames));
dofs = zeros(1, numel(meshNames));
for iMeshes = 1:numel(meshNames)
    Region1 = FEM_RegionMagnetic(0.5);
    Region1.importSurface("meshesFEM/" + meshNames(iMeshes));

    Air = MAT_Air(Region1, 1);
    Air.Mu0 = 1;

    Region1.resetBoundaryConditions()
    BCin = FEM_BCdirichlet(Region1, 1, Value=u_analytic);
    BCout = FEM_BCdirichlet(Region1, 2, Value=u_analytic);

    Exc = EXC(Air, 1);
    Exc.setValue(rhs);

    Region1.solveStatic();

    L2Err(iMeshes) = int_L2(Air.Space, Air.Mesh, Region1.Solution.Values, u_analytic);
    dofs(iMeshes) = Region1.NumberDOF;
end

%
degreeEst = (log(L2Err(1:end-1)) - log(L2Err(2:end)))./(log(dofs(1:end-1)) - log(dofs(2:end)));

assert(L2Err(end) < 1.5e-5, 'Assure that L2 error is small');
assert(mean(degreeEst) < -1.5, 'We expect the 2nd order mesh to roughly converge with order 1.5.')