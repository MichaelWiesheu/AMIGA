clear all; clc; close all; 
restoredefaultpath

addpath(genpath("../../../"))
addpath("data/");


%%
data = readtable("data/steinmetz_values.txt");

omega = 2*pi*data.f_stator;
% mechanical synchronous speed
omega_syn = omega / data.pp; 

%% Steinmetz circuit
V = MNA_VoltageSource(@(t) 325*sin(omega*t));
R_st = MNA_Resistor(data.R_st);
L_sig_st = MNA_Inductor(data.L_sig_st);
L_h = MNA_Inductor(data.Lh);
R_rt = MNA_Resistor(data.R_rt);
L_sig_rt = MNA_Inductor(data.L_sig_rt);
R_mech = MNA_Resistor_nonlin(data.R_rt);

Circuit = MNA();
Circuit.addNodes(0:5);
Circuit.addElement(V, [1,0]);
Circuit.addElement(R_st, [1,2]);
Circuit.addElement(L_sig_st, [2,3]);
Circuit.addElement(L_h, [3,0]);
Circuit.addElement(L_sig_rt, [3,4]);
Circuit.addElement(R_rt, [4,5]);
Circuit.addElement(R_mech, [5,0]);

%% Harmonic simulation of Steinmetz circuit for different slips
slips = linspace(-1,1,100);
slips(end) = 1 - 1e-10;
torques = zeros(size(slips));

Circuit.setFundamentalFrequency(data.f_stator);

for iSlip = 1:numel(slips)

    s = slips(iSlip);

    R_slip = data.R_rt*(1-s)/s;
    R_mech.updateResistance(R_slip);
    
    Circuit.solveHarmonic("Verbose", false);
    
    omega_mech = (1-s)*omega_syn;
    torques(iSlip) = -3 * mean(R_mech.Solution.PowerLoss) / omega_mech;
end

%%
omega_mech = (1-slips)*omega_syn;
Speed = omega_mech'*60/2/pi;

Torque = torques';
T = table(Speed, Torque);
writetable(T, "data/speed_torque_steinmetz.txt")

figure
grid on 
hold on
plot(Speed, Torque)

T = readtable("data/speed_torque_numeric.txt");
plot(T.Speed, T.Torque)

ref = readtable("speed_torque_measurement.txt");
scatter(ref.Speed,  ref.Torque)

legend(["Steinmetz", "Numeric", "Measurement"]);
xlabel("Speed (rpm)");
ylabel("Torque (Nm");