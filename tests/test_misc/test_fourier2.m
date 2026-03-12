clear all; close all; clc
restoredefaultpath

addpath(genpath("../../"));

%% Test1
T = 3;
N = 31;
t = linspace(0, T, N);
t(end) = [];

omega0 = 2*pi/T;
f1 = 2; theta1 = -2.5;
f2 = 5; theta2 = 1.5;

A0 = 0.5;
A1 = 1.5;
A2 = 0.3;
y = A0 + A1*cos(omega0*f1*t + theta1) + A2*cos(omega0*f2*t + theta2);

yhat = fourierForward(y, 2);
y_rec = fourierInverse(yhat, 2, numel(y));

figure(1)
hold on
plot(t, y)
scatter(t, y_rec);

% Automatic testing
% reconstruction error
assert(norm(y-y_rec)<1e-12);
% amplitudes and phases
assert(norm(yhat(1) - A0) < 1e-12);
assert(norm(abs(yhat(f1+1)) - A1) < 1e-12);
assert(norm(abs(yhat(f2+1)) - A2) < 1e-12);
assert(norm(angle(yhat(f1+1)) - theta1) < 1e-12);
assert(norm(angle(yhat(f2+1)) - theta2) < 1e-12);

%% Test2
rng(42);
N = 11;
y = rand(5,4,N,7);
[yhat, dyhat_dy] = fourierForward(y, 3);
y_rec = fourierInverse(yhat, 3, N);

assert(all(abs(y-y_rec) <1e-12, "all"))

% Jacobian
dyhat_dy_num = zeros(size(dyhat_dy));

for iT = 1:N
    step = ones(5,4,1,7)*1e-8;
    y1 = y_rec;
    y1(:,:,iT,:) = y1(:,:,iT,:) + step;
    yhat1 = fourierForward(y1, 3);
    dyhat_dy_num(:,:,:,:,iT) = (yhat1-yhat)./step;
end

e_rel = 1e-5;
e_abs = 1e-4;

err = abs(dyhat_dy_num-dyhat_dy)./(max(abs(dyhat_dy*e_rel), e_abs*ones(size(dyhat_dy))));

indices = find(err>1);
if numel(indices) > 0
    errValsAna = dyhat_dy(indices);
    errValsNum = dyhat_dy_num(indices);
    [I1,I2,I3,I4,I5] = ind2sub(size(dyhat_dy_num), indices);
end

maxErrf = max(err, [], 'all');

assert(maxErrf<1, "Error norm must be smaller than one")
%% Test3
K = 9;
N = 17;
yhat = rand(5,4,K,7);
[y_rec, dy_dyhat] = fourierInverse(yhat, 3, N);
yhat_rec = fourierForward(y_rec, 3);

assert(all(abs(yhat_rec-yhat) <1e-12, "all"))

%%
% Jacobian
dy_dyhat_num = zeros(size(dy_dyhat));

for iT = 1:K
    step = 1i*ones(5,4,1,7)*1e-8;
    yhat1 = yhat;
    yhat1(:,:,iT,:) = yhat1(:,:,iT,:) + step;
    y1 = fourierInverse(yhat1, 3, N);
    dy_dyhat_num(:,:,:,:,iT) = (y1-y_rec)./step;
end

e_rel = 1e-5;
e_abs = 1e-4;

dy_dyhat = imag(dy_dyhat);
dy_dyhat_num = imag(dy_dyhat_num);
err = abs(dy_dyhat_num-dy_dyhat)./(max(abs(dy_dyhat*e_rel), e_abs*ones(size(dy_dyhat))));

indices = find(err>1);
if numel(indices) > 0
    errValsAna = dy_dyhat(indices);
    errValsNum = dy_dyhat_num(indices);
    [I1,I2,I3,I4,I5] = ind2sub(size(dy_dyhat_num), indices);
end

maxErrf = max(err, [], 'all');

assert(maxErrf<1, "Error norm must be smaller than one")


%% Test4
N = 123;
y = rand(N, 1);

[yhat, yhat_dy] = fourierForward(y, 1);
[y_rec, dy_dyhat] = fourierInverse(yhat, 1, N);

yhat_dy = squeeze(yhat_dy);
dy_dyhat = squeeze(dy_dyhat);

% Reconstruction check
maxErr = max(abs(y - y_rec));
fprintf('Reconstruction error: %.3e\n', maxErr);
assert(maxErr < 1e-12);

%% Finite-difference test (forward)
eps = 1e-3;
dy = randn(N,1);
dy = dy / norm(dy);

y1 = fourierForward(y + eps*dy, 1);
dy_fw  = (y1 - yhat) / eps;

dy_lin = yhat_dy * dy;

maxErr = norm(dy_fw - dy_lin);
fprintf('Forward Jacobian error: %.3e\n', maxErr);
assert(maxErr < 1e-12);

%% Finite-difference test (inverse)
dyhat = randn(size(yhat)) + 1j*randn(size(yhat));
dyhat = dyhat ./ abs(dyhat);

y_fd = fourierInverse(yhat + eps*dyhat, 1, N);
dyhat_fd = (y_fd - y_rec) / eps;

dy_lin = real(dy_dyhat * dyhat);

maxErr = norm(dyhat_fd - dy_lin);
fprintf('Inverse Jacobian error: %.3e\n', maxErr);
assert(maxErr < 1e-11);