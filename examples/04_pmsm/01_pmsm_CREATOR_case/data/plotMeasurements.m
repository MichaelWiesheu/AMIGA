TorqueMeas = flip(reshape(load('Torque_meas_pos.mat').Torque_meas_pos', 10, 13), 1);
rpmMeas = flip(reshape(load('Speed_meas_pos.mat').Speed_meas_pos', 10, 13), 1);
etaMeas = flip(reshape(load('Eff_meas_pos.mat').Eff_meas_pos, 10, 13), 1);

%%
rpmPlot = linspace(min(rpmMeas, [], "all"), max(rpmMeas, [], "all"), 30);
torquePlot = linspace(min(TorqueMeas, [], "all"), max(TorqueMeas, [], "all"), 30);

[XX,YY] = meshgrid(rpmPlot,torquePlot);
etaPlot = griddata(rpmMeas,TorqueMeas,etaMeas,XX,YY,'linear');

%%
subplot(1,2,2);
[C, h] = contourf(XX, YY, etaPlot, [0,30,60,70,80,87,90,91,92], 'LineColor', 'k');
clabel(C,h); 
xlabel("Speed (rpm)");
ylabel("Torque (Nm)");
title("Efficiency Map Measured");
set(gca, "FontSize", 14)
cb = colorbar();
title(cb, '$\eta (\%)$', 'Interpreter', 'latex');
colormap('winter');
ylim([0,0.13])
xlim([500,7000])


