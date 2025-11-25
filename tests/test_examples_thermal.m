% Thermal examples
try
    run('../examples/thermal/ex_thermal_im/ex_thermal_im_performance.m')
catch
    disp(['An error has been found in ', 'ex_thermal_im_performance.m'])
    exit(1)
end

try
    run('../examples/thermal/ex_thermal_im/ex_thermal_im_cooldown.m')
catch
    disp(['An error has been found in ', 'ex_thermal_im_cooldown.m'])
    exit(1)
end