try
    run('test_int_D_DC/test_int_D_DC_ev_C_eu.m')
catch
    disp(['An error has been found in ', 'test_int_D_DC_ev_C_eu.m'])
    exit(1)
end

try
    run('test_int_D_DC/test_int_D_DC_f_v.m')
catch
    disp(['An error has been found in ', 'test_int_D_DC_f_v.m'])
    exit(1)
end

try
    run('test_int_D_DC/test_int_D_DC_gradu_gradv.m')
catch
    disp(['An error has been found in ', 'test_int_D_DC_gradu_gradv.m'])
    exit(1)
end

try
    run('test_int_D_DC/test_int_D_DC_gradu_nu_gradv.m')
catch
    disp(['An error has been found in ', 'test_int_D_DC_gradu_nu_gradv.m'])
    exit(1)
end

try
    run('test_int_D_DC/test_int_D_DC_gradu_u_nu_gradv.m')
catch
    disp(['An error has been found in ', 'test_int_D_DC_gradu_u_nu_gradv.m'])
    exit(1)
end

try
    run('test_int_D_DC/test_int_D_DC_gradv_Br_bot.m')
catch
    disp(['An error has been found in ', 'test_int_D_DC_gradv_Br_bot.m'])
    exit(1)
end
try
    run('test_int_D_DC/test_int_D_DC_Omega.m')
catch
    disp(['An error has been found in ', 'test_int_D_DC_Omega.m'])
    exit(1)
end

exit(0);