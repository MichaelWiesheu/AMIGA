clear all; clc; close all; 
restoredefaultpath

addpath(genpath("../../../"))

%% CREATOR CASE: Permanent Magnet Synchronous Machine
% This example analyzes the PMSM published at
% https://repository.tugraz.at/records/sns1d-77m43

%% basic geometry setup
ex_pmsm_CREATOR_01_setup();

y0 = Motor.solveStatic();

%% torque map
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
            % rotating angle such that phase U coincides with magnet
            ZeroOffset = deg2rad(15);
            Coupling.setRotationAngle(angle + ZeroOffset);
            y0 = Motor.solveStatic(angle, y0, "Verbose", false);
            Torques(iAngle) = Coupling.Solution.Torque;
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

save("data/TorqueMap.mat", "Id", "Iq", "PsiD", "PsiQ", "IdIqTorques")

%% Plot torque map
figure(11)
clf
subplot(1,2,1)
contourf(ID, IQ, IdIqTorques, -0.5:0.05:0.5);

xlabel("Id (A)")
ylabel("Iq (A)")
zlabel("Torque (Nm)")
title("DQ current map: Simulation")
cb = colorbar();
cb.Label.String = 'Torque (Nm)';
set(gca, "FontSize", 16)

%% Compare to analytic values
Psi_pm = 0.1144;
Ld = 0.2055;
Lq = 0.332;
subplot(1,2,2)
T_ana = @(id,iq) 1.5*2*(Psi_pm*iq + (Ld-Lq).*id.*iq);
surf(ID,IQ,T_ana(ID,IQ))
C = contourf(ID,IQ,T_ana(ID,IQ));

xlabel("Id (A)")
ylabel("Iq (A)")
zlabel("Torque (Nm)")
title("DQ current map: Analytical")
cb = colorbar();
cb.Label.String = 'Torque (Nm)';
set(gca, "FontSize", 16)

%% Extract parameters
% average over rotation angles
Psi_pm = mean(PsiD(3,:,:), "all") % average Psi_d where i_d = 0
Lq = mean(PsiQ, 3)./IQ;
Ld = (mean(PsiD, 3) - Psi_pm)./ID;

% average values over non-inf values
Ld = mean(Ld([1,2,4,5],:), "all")
Lq = mean(Lq(:,[1,2,4,5]), "all")

%% id/iq flux map
figure

subplot(1,2,1)
contourf(ID,IQ, mean(PsiD, 3));
colorbar();
clim([-0.2,0.2]);
xlabel("id (A)")
ylabel("iq (A)")
title("Flux Psi_d")

subplot(1,2,2)
contourf(ID,IQ, mean(PsiQ, 3));
colorbar();
clim([-0.2,0.2]);
xlabel("id (A)")
ylabel("iq (A)")
title("Flux Psi_q")
