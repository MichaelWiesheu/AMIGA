try
    run('test_int_D_DC_DC/test_int_D_DC_DC_gradu_gradv.m')
catch
    disp(['An error has been found in ', 'test_int_D_DC_DC_gradu_gradv.m'])
    exit(1)
end

try
    run('test_int_D_DC_DC/test_int_D_DC_DC_gradu_nu_gradv.m')
catch
    disp(['An error has been found in ', 'test_int_D_DC_DC_gradu_nu_gradv.m'])
    exit(1)
end

try
    run('test_int_D_DC_DC/test_int_D_DC_DC_gradu_u_gradv.m')
catch
    disp(['An error has been found in ', 'test_int_D_DC_DC_gradu_u_gradv.m'])
    exit(1)
end

try
    run('test_int_D_DC_DC/test_int_D_DC_DC_gradu_u_gradv_v.m')
catch
    disp(['An error has been found in ', 'test_int_D_DC_DC_gradu_u_gradv_v.m'])
    exit(1)
end

try
    run('test_int_D_DC_DC/test_int_D_DC_DC_gradu_u_nu_gradv.m')
catch
    disp(['An error has been found in ', 'test_int_D_DC_DC_gradu_u_nu_gradv.m'])
    exit(1)
end

try
    run('test_int_D_DC_DC/test_int_D_DC_DC_gradu_u_nu_gradv_v.m')
catch
    disp(['An error has been found in ', 'test_int_D_DC_DC_gradu_u_nu_gradv_v.m'])
    exit(1)
end

try
    run('test_int_D_DC_DC/test_int_D_DC_DC_gradv_Br_bot.m')
catch
    disp(['An error has been found in ', 'test_int_D_DC_DC_gradv_Br_bot.m'])
    exit(1)
end

try
    run('test_int_D_DC_DC/test_int_D_DC_DC_gradv_v_Br_bot.m')
catch
    disp(['An error has been found in ', 'test_int_D_DC_DC_gradv_v_Br_bot.m'])
    exit(1)
end

try
    run('test_int_D_DC_DC/test_int_D_DC_DC_Omega.m')
catch
    disp(['An error has been found in ', 'test_int_D_DC_DC_Omega.m'])
    exit(1)
end

exit(0);