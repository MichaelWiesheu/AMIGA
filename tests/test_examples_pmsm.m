% PMSM Examples
try
    run('../examples/pmsm/ex_pmsm1/ex_pmsm1.m')
catch
    disp(['An error has been found in ', 'ex_pmsm1.m'])
    exit(1)
end

try
    run('../examples/pmsm/ex_pmsm2/ex_pmsm2_iga.m')
catch
    disp(['An error has been found in ', 'ex_pmsm2_iga.m'])
    exit(1)
end

try
    run('../examples/pmsm/ex_pmsm2/ex_pmsm2_fem.m')
catch
    disp(['An error has been found in ', 'ex_pmsm2_fem.m'])
    exit(1)
end

try
    run('../examples/pmsm/ex_pmsm3/ex_pmsm3.m')
catch
    disp(['An error has been found in ', 'ex_pmsm3.m'])
    exit(1)
end

try
    run('../examples/pmsm/ex_pmsm4/ex_pmsm4.m')
catch
    disp(['An error has been found in ', 'ex_pmsm4.m'])
    exit(1)
end

try
    run('../examples/pmsm/ex_pmsm5/ex_pmsm5.m')
catch
    disp(['An error has been found in ', 'ex_pmsm5.m'])
    exit(1)
end

try
    run('../examples/pmsm/ex_pmsm5/ex_pmsm5a.m')
catch
    disp(['An error has been found in ', 'ex_pmsm5a.m'])
    exit(1)
end


exit(0);