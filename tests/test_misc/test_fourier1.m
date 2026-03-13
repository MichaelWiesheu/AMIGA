clear all; close all; clc
restoredefaultpath

addpath(genpath("../../"));

%%

T = 3;
N = 300;
ts = linspace(0, T, N);
ts(end) = [];

omega = 2*pi/T;
f1 = 3; theta1 = -2.5;
f2 = 5; theta2 = 1.5;

A0 = 0.5;
A1 = 1.5;
A2 = 0.3;
y = @(t) A0 + A1*cos(omega*f1*t + theta1) + A2*cos(omega*f2*t + theta2);

figure(1)
clf
hold on
plot(ts, y(ts))

%% Real valued
dts = gradient(ts);
alpha0 = 1/T*sum(y(ts).*dts);
alpha1 = 2/T*sum(y(ts).*cos(f1*omega.*ts).*dts);
alpha2 = 2/T*sum(y(ts).*cos(f2*omega.*ts).*dts);
beta1 = 2/T*sum(y(ts).*sin(f1*omega.*ts).*dts);
beta2 = 2/T*sum(y(ts).*sin(f2*omega.*ts).*dts);

y1 = @(t) alpha0 + alpha1*cos(omega*f1*t) + alpha2*cos(omega*f2*t) + beta1*sin(omega*f1*t) + beta2*sin(omega*f2*t);

scatter(ts, y1(ts))

%% Complex valued
gamma0 = 1/T*sum(y(ts).*dts);
gamma1 = 2/T*sum(y(ts).*exp(-1i*f1*omega.*ts).*dts);
gamma2 = 2/T*sum(y(ts).*exp(-1i*f2*omega.*ts).*dts);

y2 = @(t) real(gamma0 + gamma1*exp(1i*omega*f1*t) + gamma2*exp(1i*omega*f2*t));

scatter(ts, y2(ts))

assert(abs(gamma0 - alpha0) < 1e-15);
assert(abs(real(gamma1) - alpha1) < 1e-15);
assert(abs(real(gamma2) - alpha2) < 1e-15);
assert(abs(-imag(gamma1) - beta1) < 1e-15);
assert(abs(-imag(gamma2) - beta2) < 1e-15);

%% FFT
gamma = fourierForward(y(ts), 2);

assert(abs(gamma(1) - gamma0) < 1e-15)
assert(abs(gamma(f1+1) - gamma1) < 1e-15)
assert(abs(gamma(f2+1) - gamma2) < 1e-15)