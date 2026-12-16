clear all; close all; clc
restoredefaultpath

addpath(genpath("../../"));

%% Circuit Elements
f = 50;
V1 = MLA_VoltageSource(@(t) 50);
R1 = MLA_Resistor(1);
R2 = MLA_Resistor(1);
R3 = MLA_Resistor(1);
R4 = MLA_Resistor(1);
R5 = MLA_Resistor(1);
R6 = MLA_Resistor(1);
R7 = MLA_Resistor(1);


%% Circuit Connection
Circuit = MLA();
Circuit.addElement(V1, [1,2], false);
Circuit.addElement(R1, [2,3], false);
Circuit.addElement(R2, [1,4], false);
%%
Circuit.addElement(R3, [3,5], false);
Circuit.addElement(R4, [4,6], false);
Circuit.addElement(R5, [5,8], false);
Circuit.addElement(R6, [6,7], false);
Circuit.addElement(R7, [7,8]);

%% Static Case
Circuit.solveStatic();
