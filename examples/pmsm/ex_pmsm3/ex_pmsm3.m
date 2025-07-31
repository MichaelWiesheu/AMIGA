clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"));

%% Rotor
% Geometry
[srfRotor, regionsRotor, boundariesRotor, paramsRotor] = GEO_SPMrotor_1(preview=false, MR=0.5);
%
% Discretization
Rotor = IGA_RegionMagnetic([15, 15], [2, 2], 30.1e-3);
Rotor.importSurface(srfRotor, regionsRotor, boundariesRotor);
Rotor.calculatePlotPoints([10, 10]);
% Materials
Rotor.resetMaterials();
RotorCore = MAT_Isovac_800_50A(Rotor, 1);
MAT_Air(Rotor, 2);
Magnet1 = MAT_Magnet(Rotor, 3, @(x,y) atan2(y,x), "Remanence", 0.41, "RelativePermeability", 1.1);
Magnet2 = MAT_Magnet(Rotor, 4, @(x,y) atan2(y,x)+pi, "Remanence", 0.41, "RelativePermeability", 1.1);
% Boundary Conditions
Rotor.resetBoundaryConditions()
IGA_BCfloating(Rotor, 2);
IGA_BCperiodic(Rotor, 3, 4);

%% Stator
[srfStator, regionsStator, boundariesStator, paramsStator] = GEO_CONstator_1(preview=false, LumpWindings=false);
% Discretization
Stator = IGA_RegionMagnetic([8, 8], [2, 2], 30.1e-3);
Stator.importSurface(srfStator, regionsStator, boundariesStator);
Stator.calculatePlotPoints([10, 10]);
% Materials
Stator.resetMaterials();
StatorCore = MAT_Isovac_800_50A(Stator, 1);
MAT_Air(Stator, 2);
StatorWindings = MAT_Copper(Stator, 3:8);
% Boundary Conditions
Stator.resetBoundaryConditions()
IGA_BCdirichlet(Stator, 1);
IGA_BCperiodic(Stator, 3, 4);

%% Circuit connection
phase0 = -20;
NumberWindings = 328;
I0 = 0;
pp = 2;

phaseDefU(1).Regions = 3;        phaseDefU(1).Direction = 1;
phaseDefU(2).Regions = 6;        phaseDefU(2).Direction = -1;
phaseDefV(1).Regions = 5;        phaseDefV(1).Direction = 1;
phaseDefV(2).Regions = 8;        phaseDefV(2).Direction = -1;
phaseDefW(1).Regions = 7;        phaseDefW(1).Direction = 1;
phaseDefW(2).Regions = 4;        phaseDefW(2).Direction = -1;

CircuitSt = MNA();
CircuitSt.addNodes(0:3);
Iu = MNA_CurrentSource(@(t) I0 * sind(pp*t + phase0));
Iv = MNA_CurrentSource(@(t) I0 * sind(pp*t + phase0 - 120));
Iw = MNA_CurrentSource(@(t) I0 * sind(pp*t + phase0 + 120));
CircuitSt.addElement(Iu, [0,1]);
CircuitSt.addElement(Iv, [0,2]);
CircuitSt.addElement(Iw, [0,3]);

PhaseU = MNA_StrandedConductor(StatorWindings, phaseDefU, CircuitSt, [1,0], "NumberWindings", NumberWindings, "Resistance", 8.95/2, "PlotColor", TUDa_getColor("9c"), "Conductivity", 5.9e7);
PhaseV = MNA_StrandedConductor(StatorWindings, phaseDefV, CircuitSt, [2,0], "NumberWindings", NumberWindings, "Resistance", 8.95/2, "PlotColor", TUDa_getColor("4c"));
PhaseW = MNA_StrandedConductor(StatorWindings, phaseDefW, CircuitSt, [3,0], "NumberWindings", NumberWindings, "Resistance", 8.95/2, "PlotColor", TUDa_getColor("1c"));

%% Coupling
Coupling = CPL_HarmonicMortaring(Rotor, 1, Stator, 2);
Coupling.setHarmonics("automatic", "SymmetryType", "periodic", "IncludeOffset", true);

%%
Motor = PMSM_MotorClass(Rotor, Stator, Coupling);
Motor.addElement(CircuitSt);
Motor.addElement(PhaseU);
Motor.addElement(PhaseV);
Motor.addElement(PhaseW);

%%
Motor.plotGeometry();
PhaseU.plotWindingCurrent();
PhaseV.plotWindingCurrent();
PhaseW.plotWindingCurrent();

%%
Motor.setRotationAngle(0, "deg");
Motor.solveStatic();

%%
Motor.plotMagneticPotentialLines();
%%
y0 = zeros(Motor.NumberDOF, 1);
angles = 0:0.5:60;
Torque = zeros(size(angles));
for iAngle = 1:numel(angles)
    angle = angles(iAngle);
    Motor.setRotationAngle(angle, "deg");
    y0 = Motor.solveStatic(angle, y0);
    Torque(iAngle) = Coupling.Solution.Torque * pp;
end

%% Simulation vs Measurement
figure(7)
clf
hold on
grid on
plot(angles, Torque);
Measurement = readtable("TorqueMeasurement.txt");
plot(Measurement.Angle, Measurement.Torque);
xlabel("Angle");
ylabel("Torque (Nm)");
legend(["Simulation", "Measurement"]);
title("Cogging Torque Simulation vs Measurement");
drawnow();

%% Efficiency Map
currents = [0, 0.01,0.025,0.05:0.05:0.45];
rpms = linspace(100, 7000, 70);
Torques = zeros(numel(currents), 1);
Pjoule = zeros(numel(currents), numel(rpms));
Pcore = zeros(numel(currents), numel(rpms));
Pmech = zeros(numel(currents), numel(rpms));

for iCurrent = 1:numel(currents)
    I0 = currents(iCurrent);
    Iu.Current = @(t) I0 * sind(pp*t + phase0);
    Iv.Current = @(t) I0 * sind(pp*t + phase0 - 120);
    Iw.Current = @(t) I0 * sind(pp*t + phase0 + 120);

    % Torque sweep
    y0 = zeros(Motor.NumberDOF, 1);
    angles = 0:3:87;
    % angles = 0:1:89;
    Torque = zeros(size(angles));
    Sol = zeros(Motor.NumberDOF, numel(angles));
    progressbar("Angle sweep");
    for iAngle = 1:numel(angles)
        angle = angles(iAngle);
        Motor.setRotationAngle(angle, "deg");
        y0 = Motor.solveStatic(angle, y0, false);
        Torque(iAngle) = Coupling.Solution.Torque *pp;
        Sol(:,iAngle) = Motor.Solution.Values;
        progressbar(iAngle/numel(angles));
    end
    progressbar("done");
    
    % Mechanical power
    Motor.postprocess(angles, Sol);
    Rotor.Solution.RotationAngle = deg2rad(angles);
    AzRt = Rotor.Solution.Values;
    AzSt = Stator.Solution.Values;
    
    omegasMech = 2*pi*rpms/60;
    
    Pmech(iCurrent,:) = omegasMech*mean(Torque);
    
    % core losses
    dTs = deg2rad(sum(gradient(angles)))./omegasMech;
    [Pcrt, Phrt] = int_steinmetz(RotorCore.Space, RotorCore.Mesh, dTs, AzRt(RotorCore.Space.gnum, :), "length", Rotor.Length);
    [Pcst, Phst] = int_steinmetz(StatorCore.Space, StatorCore.Mesh, dTs, AzSt(StatorCore.Space.gnum, :), "length", Stator.Length);

    Pcore(iCurrent, :) = pp* (Pcrt+Phrt + Pcst + Phst);
    
    % joule losses
    Pjoule(iCurrent,:) = -pp*mean(PhaseU.Solution.PowerLoss +PhaseV.Solution.PowerLoss + PhaseW.Solution.PowerLoss);
    % torque
    Torques(iCurrent) = mean(Torque);
end
%%
a = 3e-9;
b = 30e-5;
Pfriction = repmat(rpms.^2.*a + rpms.*b, [numel(currents), 1]);

%%
Ptotal = Pmech+Pjoule+Pcore+Pfriction;
Plosses = Pjoule+Pcore+Pfriction;
eta = 1 - Plosses ./ Ptotal;

%%
[XX,YY] = meshgrid(rpms, Torques);

%%
Pmax = 70;
etaCap = eta;
etaCap(Ptotal > Pmax) = NaN;

figure(21)
[c, h] = contourf(XX,YY,etaCap, [0,20,30,60,70,80,87,90,91,92]/100, 'LineColor', 'k');
clabel(c,h,'interpreter','latex','FontSize',12','Color','k','LabelSpacing' ,200);%from KHK for A01 proposal 
xlabel('$\mathrm{Speed}\,\mathrm{(rpm)}$','interpreter','latex','FontSize',12);
ylabel('$\mathrm{Torque}\,\mathrm{(Nm)}$','interpreter','latex','FontSize',12);
zlabel('$\mathrm{Efficiency}}\,\mathrm{(\%)}$','interpreter','latex','FontSize',12);
title('Efficiency Map','interpreter','latex','FontSize',16');
set(gca,'FontSize',12,'TickLabelInterpreter','latex');
cb = colorbar('FontSize', 12, 'TickLabelInterpreter', 'latex'); % Create colorbar
title(cb, '$\mathrm{\eta} (\%)$', 'Interpreter', 'latex'); % Set label
colormap('jet');
ylim([0,0.13])
xlim([500,7000])
%%
% figure(5)
% clf
% hold on
% plot(rpms, Phrt*leq, "Color", TUDa_getColor(1), "LineStyle","-")
% plot(rpms, Pcrt*leq, "Color", TUDa_getColor(3), "LineStyle","-")
% plot(rpms, Phst*leq, "Color", TUDa_getColor(7), "LineStyle","-")
% plot(rpms, Pcst*leq, "Color", TUDa_getColor(9), "LineStyle","-")
% legend(["Hysteresis Loss Rotor", "Classical Loss Rotor", "Hysteresis Loss Stator", "Classical Loss Stator"])
% title("Stator Losses")
%%
