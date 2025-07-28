% Magnet Examples
try
    run('../examples/magnet/ex_magnet1/ex_magnet1_iga.m')
catch
    disp(['An error has been found in ', 'ex_magnet1_iga.m'])
    exit(1)
end

try
    run('../examples/magnet/ex_magnet1/ex_magnet1_fem.m')
catch
    disp(['An error has been found in ', 'ex_magnet1_fem.m'])
    exit(1)
end

exit(0);