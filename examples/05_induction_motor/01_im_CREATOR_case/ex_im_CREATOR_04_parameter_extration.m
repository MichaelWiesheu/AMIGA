clear all; close all; clc;
restoredefaultpath

addpath(genpath("../../../"));

%%
ex_im_CREATOR_01_setup();

%% No-Load test
Stator.setFundamentalFrequency(f_stator);
Coupling.setFundamentalFrequency(f_stator);
Rotor.setFundamentalFrequency(1e-10);
MotorSim.solveHarmonic("Verbose", true);

fftU = fourierForward(VoltageSourceU.Solution.Voltage, 2);
U_ = poles*fftU(2);
fftI = fourierForward(VoltageSourceU.Solution.Current, 2);
I_ = -fftI(2);
% rms values
U_nl = abs(U_)/sqrt(2);
I_nl = abs(I_)/sqrt(2);
P_nl = real(U_*conj(I_))/2; % == mean(VoltageSourceU.Solution.Power)*poles

%% plots
plotMotor = PMSM_MotorClass(RotorField, StatorField, Coupling); % use the motor class to plot potential lines correctly
RotorField.calculatePlotPoints([10, 10])
plotMotor.plotMagneticPotentialLines(0.0)

%% automatic testing: energy sanity check
Pcu = StatorCircuit.Elements(5).Element.Solution.PowerLoss + StatorCircuit.Elements(6).Element.Solution.PowerLoss + StatorCircuit.Elements(7).Element.Solution.PowerLoss;
Pfe = StatorCore.Solution.PowerLoss;
Pin = VoltageSourceU.Solution.Power + VoltageSourceV.Solution.Power + VoltageSourceW.Solution.Power;
Perror = mean(Pin+Pcu+Pfe);
assert(Perror < 1e-7)


%% Locked rotor test
MotorSim.setFundamentalFrequency(f_stator);
MotorSim.solveHarmonic("Verbose", true);

fftU = fourierForward(VoltageSourceU.Solution.Voltage, 2);
U_ = poles*fftU(2);
fftI = fourierForward(VoltageSourceU.Solution.Current, 2);
I_ = -fftI(2);
% rms values
U_bl = abs(U_)/sqrt(2);
I_bl = abs(I_)/sqrt(2);
P_bl = real(U_*conj(I_))/2; % == mean(VoltageSourceU.Solution.Power)*poles

%% plots
plotMotor = PMSM_MotorClass(RotorField, StatorField, Coupling);
RotorField.calculatePlotPoints([10, 10])
plotMotor.plotMagneticPotentialLines(0.0)

%% automatic testing: energy sanity check
Pcu = StatorCircuit.Elements(5).Element.Solution.PowerLoss + StatorCircuit.Elements(6).Element.Solution.PowerLoss + StatorCircuit.Elements(7).Element.Solution.PowerLoss;
for iResistor = 1:numel(RotorCircuit.Elements)
    if isa(RotorCircuit.Elements(iResistor).Element, "MNA_Resistor")
        Pcu = Pcu + RotorCircuit.Elements(iResistor).Element.Solution.PowerLoss;
    end
end
for iBar = 1:numel(Bar)
    Pcu = Pcu + Bar(iBar).Solution.PowerLoss;
end

Pfe = StatorCore.Solution.PowerLoss + RotorCore.Solution.PowerLoss;
Pin = VoltageSourceU.Solution.Power + VoltageSourceV.Solution.Power + VoltageSourceW.Solution.Power;
Perror = mean(Pin+Pcu+Pfe);
assert(Perror < 1e-7)

%% Steinmetz equivalent cuircuit: UMANS/Fitzgerald chapter 6.6
R_st = 2.329852; % measured

% noload
Snl = U_nl*I_nl;
Qnl = sqrt(Snl^2 - P_nl^2);

Xnl = Qnl/I_nl^2;

% blocked rotor
S_bl = U_bl*I_bl;
Q_bl = sqrt(S_bl^2 - P_bl^2);

X_bl = Q_bl/I_bl^2;
R_bl = P_bl/I_bl^2;

% assuming L1 / L2 = rL1L2
rL1L2 = 1;
X2 = fsolve(@(x) (X_bl - rL1L2*x)*(Xnl-rL1L2*x)/(Xnl - X_bl) - x, 0.01);
X1 = rL1L2*X2;

Xm = Xnl - X1;
R_rt = (R_bl - R_st)*((X2 + Xm)/Xm)^2;

Lh = Xm/omega;
L_sig_rt = X2 / omega;
L_sig_st = X1 / omega;

T = table(Lh, R_st, R_rt, L_sig_st, L_sig_rt, f_stator, pp)
writetable(T, "data/steinmetz_values.txt");
