clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"));

%% Rotor
% Geometry
[srfRotor, regionsRotor, boundariesRotor, paramsRotor] = GEO_SPMrotor_1(preview=false);
%
% Discretization
Rotor = IGA_RegionMagnetic([7, 7], [2, 2], 30.1e-3);
Rotor.importSurface(srfRotor, regionsRotor, boundariesRotor);
% Materials
Rotor.resetMaterials();
RotorCore = MAT_Isovac_250_35A(Rotor, 1);
RotorCore.setConductivity(0);
MAT_Air(Rotor, 2);
Magnet1 = MAT_Magnetic(Rotor, 3, "MagnetizationDirection", @(x,y) atan2(y,x), "Remanence", 0.41, "RelativePermeability", 1.1, "PlotColor", TUDa_getColor("3d"));
Magnet2 = MAT_Magnetic(Rotor, 4, "MagnetizationDirection", @(x,y) atan2(y,x)+pi, "Remanence", 0.41, "RelativePermeability", 1.1, "PlotColor", TUDa_getColor("3d"));
% Boundary Conditions
Rotor.resetBoundaryConditions()
IGA_BCdirichlet(Rotor, 1);
IGA_BCperiodic(Rotor, 3, 4);

%% Stator
[srfStator, regionsStator, boundariesStator, paramsStator] = GEO_CONstator_1(preview=false, LumpWindings=false);
% Discretization
Stator = IGA_RegionMagnetic([4, 4], [2, 2], 30.1e-3);
Stator.importSurface(srfStator, regionsStator, boundariesStator);
% Materials
Stator.resetMaterials();
StatorCore = MAT_Isovac_250_35A(Stator, 1);
StatorCore.setConductivity(0);
MAT_Air(Stator, 2);
StatorWindings = MAT_Copper(Stator, 3:8);
% Boundary Conditions
Stator.resetBoundaryConditions()
IGA_BCdirichlet(Stator, 1);
IGA_BCperiodic(Stator, 3, 4);

%% Circuit connection
phase0 = deg2rad(70);
NumberWindings = 328;
I0 = 0.3;
pp = 2;
Rst = 5.6;

CircuitSt = MNA();
CircuitSt.addNodes(0:3);
Iu = MNA_CurrentSource(@(t) I0 * cos(pp*t + phase0));
Iv = MNA_CurrentSource(@(t) I0 * cos(pp*t + phase0 - 2/3*pi));
Iw = MNA_CurrentSource(@(t) I0 * cos(pp*t + phase0 + 2/3*pi));
CircuitSt.addElement(Iu, [0, 1]);
CircuitSt.addElement(Iv, [0, 2]);
CircuitSt.addElement(Iw, [0, 3]);

%%
phaseDefU(1).Regions = 3;        phaseDefU(1).Direction = -1;
phaseDefU(2).Regions = 6;        phaseDefU(2).Direction = 1;
phaseDefV(1).Regions = 5;        phaseDefV(1).Direction = -1;
phaseDefV(2).Regions = 8;        phaseDefV(2).Direction = 1;
phaseDefW(1).Regions = 7;        phaseDefW(1).Direction = -1;
phaseDefW(2).Regions = 4;        phaseDefW(2).Direction = 1;

PhaseU = MNA_StrandedConductor(StatorWindings, phaseDefU, CircuitSt, [1, 0], "NumberWindings", NumberWindings, "Resistance", Rst, "PlotColor", TUDa_getColor("9c"));
PhaseV = MNA_StrandedConductor(StatorWindings, phaseDefV, CircuitSt, [2, 0], "NumberWindings", NumberWindings, "Resistance", Rst, "PlotColor", TUDa_getColor("4c"));
PhaseW = MNA_StrandedConductor(StatorWindings, phaseDefW, CircuitSt, [3, 0], "NumberWindings", NumberWindings, "Resistance", Rst, "PlotColor", TUDa_getColor("1c"));

%% Coupling
Coupling = CPL_HarmonicMortaring(Rotor, 2, Stator, 2);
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
Rotor.plotBoundaryConditions();
Stator.plotBoundaryConditions();
Coupling.CouplingInterface1.plotCouplingInterface();
Coupling.CouplingInterface2.plotCouplingInterface();

%%
Coupling.setRotationAngle(0);
y0 = Motor.solveStatic();

%%
Motor.plotMagneticFluxDensity();
Motor.plotMagneticPotentialLines();

%% Torque sweep for one operating point
angles = deg2rad(0:1:60);
Torques = zeros(size(angles));
for iAngle = 1:numel(angles)
    angle = angles(iAngle);
    Coupling.setRotationAngle(angle);
    y0 = Motor.solveStatic(angle, y0, "Verbose", true);
    Torques(iAngle) = Coupling.Solution.Torque * pp;
end

%% Simulation vs Measurement
figure(10)
clf
hold on
grid on
plot(rad2deg(angles), Torques)
referenceValues = readtable("loadReference.txt");
plot(referenceValues.Angle, referenceValues.Torque);
xlabel("Angle (°)");
ylabel("Torque (Nm)");
ylim([0, 0.2]);
legend(["Simulation", "Reference JMAG"]);
title("Torque Simulation vs Measurement");
drawnow();

%%
Id = -0.5:0.25:0.5;
Iq = -0.5:0.25:0.5;
[ID, IQ] = ndgrid(Id, Iq);

angles = deg2rad(0:2:28);
IdIqTorques = zeros(numel(Id), numel(Iq));
% nId x nIq x nAngles
PsiD = zeros(numel(Id), numel(Iq), numel(angles));
PsiQ = zeros(numel(Id), numel(Iq), numel(angles));

progressbar("Id/Iq sweep: ")
for iId = 1:numel(Id)
    for iIq = 1:numel(Iq)
        id = Id(iId);
        iq = Iq(iIq);

        I = (id^2 + iq^2)^0.5;
        phase = atan2(iq, id);

        Iu.Current = @(t) I*cos(pp*t + phase);
        Iv.Current = @(t) I*cos(pp*t + phase - 2/3*pi);
        Iw.Current = @(t) I*cos(pp*t + phase + 2/3*pi);

        Torques = zeros(size(angles));
        for iAngle = 1:numel(angles)
            angle = angles(iAngle);
            ZeroOffset = deg2rad(15);
            Coupling.setRotationAngle(angle + ZeroOffset);
            y0 = Motor.solveStatic(angle, y0, "Verbose", false);
            Torques(iAngle) = Coupling.Solution.Torque * pp;
            PsiU = PhaseU.Solution.FluxLinkage * pp;
            PsiV = PhaseV.Solution.FluxLinkage * pp;
            PsiW = PhaseW.Solution.FluxLinkage * pp;

            % dq transformation
            theta_el = pp*angle; 
            PsiD(iId, iIq, iAngle) = 2/3*(cos(theta_el)*PsiU + cos(theta_el-2/3*pi)*PsiV + cos(theta_el+2/3*pi)*PsiW);
            PsiQ(iId, iIq, iAngle) = 2/3*(-sin(theta_el)*PsiU -sin(theta_el-2/3*pi)*PsiV - sin(theta_el+2/3*pi)*PsiW);
        end

        IdIqTorques(iId, iIq) = mean(Torques);
    end
    progressbar(iId /numel(Id))
end
progressbar("done")

%%
figure(11)
clf
subplot(1,2,1)
contourf(ID, IQ, IdIqTorques)
xlabel("Id (A)")
ylabel("Iq (A)")
zlabel("Torque (Nm)")
title("DQ current map: Simulation")
cb = colorbar();
cb.Label.String = 'Torque (Nm)';
set(gca, "FontSize", 16)

%% Comparing to values according to A01, measured values
Psi_pm = 0.1144;
Ld = 0.2;
Lq = 0.332;
subplot(1,2,2)
T_ana = @(id,iq) 1.5*2*(Psi_pm*iq + (Ld-Lq).*id.*iq);
surf(ID,IQ,T_ana(ID,IQ))
contourf(ID,IQ,T_ana(ID,IQ))
xlabel("Id (A)")
ylabel("Iq (A)")
zlabel("Torque (Nm)")
title("DQ current map: Analytical")
cb = colorbar();
cb.Label.String = 'Torque (Nm)';
set(gca, "FontSize", 16)

%% Extract parameters
% average over rotation angles
Lq = mean(PsiQ, 3)./IQ
Psi_pm = mean(PsiD(3,:,:), "all")
Ld = (mean(PsiD, 3) - Psi_pm)./ID

% average values
Ld = mean(Ld([1,2,4,5],:), "all")
Lq = mean(Lq(:,[1,2,4,5]), "all")

% automatic testing
assert(abs(Lq-0.3342)<1e-4);
assert(abs(Ld-0.2013)<1e-4);

%% id/iq flux map
figure
subplot(1,2,1)
contourf(ID,IQ, mean(PsiD, 3))
xlabel("id (A)")
ylabel("iq (A)")
title("Flux Psi_d")
subplot(1,2,2)
contourf(ID,IQ, mean(PsiQ, 3))
xlabel("id (A)")
ylabel("iq (A)")
title("Flux Psi_q")