clear all; clc; close all; 
restoredefaultpath

addpath(genpath("../../../"))

%% CREATOR CASE: Permanent Magnet Synchronous Machine
% This example analyzes the PMSM published at
% https://repository.tugraz.at/records/sns1d-77m43

load("data/TorqueMap.mat");

[ID, IQ] = meshgrid(Id, Iq);
IdIqTorques = IdIqTorques';

%% plot torque map
figure(11)
clf
levels = linspace(-0.5, 0.5, 21);
contourf(ID, IQ, IdIqTorques, levels)
xlabel("Id (A)")
ylabel("Iq (A)")
zlabel("Torque (Nm)")
title("DQ current map: Simulation")
cb = colorbar();
cb.Label.String = 'Torque (Nm)';
set(gca, "FontSize", 16)

%% find MTPA curve on interpolated map
Tmap = @(i) griddata(ID, IQ, IdIqTorques, i(1), i(2), "cubic");

Trefs = 0:0.02:0.2;
idref = zeros(size(Trefs));
iqref = zeros(size(Trefs));

I = [0; 0];
for iVal = 1:numel(Trefs)
     I = MTPA(Trefs(iVal), I, Tmap);
     idref(iVal) = I(1);
     iqref(iVal) = I(2);
end

hold on
plot(idref, iqref, "Color", "blue", "LineWidth", 2)

%% mirror MTPA curve
TmapRef = @(id, iq) griddata(ID, IQ, IdIqTorques, id, iq, "cubic");

idValues = [flip(idref(2:end)), idref];
iqValues = [-flip(iqref(2:end)), iqref];
trefValues = TmapRef(idValues, iqValues);

figure
hold on
scatter(trefValues, idValues)
scatter(trefValues, iqValues)
xlabel("Reference Torque");
ylabel("MTPA Current");
legend(["Id", "Iq"]);

%% constant extrapolate by one point such that the spline also extrapolates constantly
figure(13)
clf
hold on
IdValues = [idValues(1), idValues, idValues(end)];
IqValues = [iqValues(1) iqValues, iqValues(end)];
offset = 0.5;
TrefValues = [trefValues(1)-offset, trefValues, trefValues(end)+offset];

scatter(TrefValues, IdValues)
scatter(TrefValues, IqValues)

save("data/MTPA_curve.mat", "IdValues", "IqValues", "TrefValues");

IdSpline = pchip(TrefValues, IdValues);
IqSpline = pchip(TrefValues, IqValues);
testTorques = linspace(-1.3, 1.3, 1000);
plot(testTorques, ppval(IdSpline, testTorques));
plot(testTorques, ppval(IqSpline, testTorques));

%%
function iref = MTPA(Tref, i0, Tmap)
    fun = @(i) i(1)^2 + i(2)^2;
    opts = optimoptions(@fmincon, 'Display', 'none', 'Algorithm', 'interior-point');
    iref = fmincon(fun, i0, [], [], [], [], [], [], @(i) minTorque(i, Tref, Tmap), opts);
end

function [c, ceq] = minTorque(i, Tref, Tmap)
    c = Tref - Tmap(i);
    ceq = [];
end