try
    run('test_int_D_DP/test_int_D_DP_ev_C_eu_u.m')
catch
    disp(['An error has been found in ', 'test_int_D_DP_ev_C_eu_u.m'])
    exit(1)
end

try
    run('test_int_D_DP/test_int_D_DP_gradu_nu_gradv_v.m')
catch
    disp(['An error has been found in ', 'test_int_D_DP_gradu_nu_gradv_v.m'])
    exit(1)
end

try
    run('test_int_D_DP/test_int_D_DP_gradu_u_gradv.m')
catch
    disp(['An error has been found in ', 'test_int_D_DP_gradu_u_gradv.m'])
    exit(1)
end

try
    run('test_int_D_DP/test_int_D_DP_gradu_u_gradv_v.m')
catch
    disp(['An error has been found in ', 'test_int_D_DP_gradu_u_gradv_v.m'])
    exit(1)
end

try
    run('test_int_D_DP/test_int_D_DP_gradu_u_nu_gradv.m')
catch
    disp(['An error has been found in ', 'test_int_D_DP_gradu_u_nu_gradv.m'])
    exit(1)
end

try
    run('test_int_D_DP/test_int_D_DP_gradu_u_nu_gradv_v.m')
catch
    disp(['An error has been found in ', 'test_int_D_DP_gradu_u_nu_gradv_v.m'])
    exit(1)
end

try
    run('test_int_D_DP/test_int_D_DP_gradv_Br_bot.m')
catch
    disp(['An error has been found in ', 'test_int_D_DP_gradv_Br_bot.m'])
    exit(1)
end

try
    run('test_int_D_DP/test_int_D_DP_gradv_v_Br_bot.m')
catch
    disp(['An error has been found in ', 'test_int_D_DP_gradv_v_Br_bot.m'])
    exit(1)
end

try
    run('test_int_D_DP/test_int_D_DP_omega2_r.m')
catch
    disp(['An error has been found in ', 'test_int_D_DP_omega2_r.m'])
    exit(1)
end

try
    run('test_int_D_DP/test_int_D_DP_Omega.m')
catch
    disp(['An error has been found in ', 'test_int_D_DP_Omega.m'])
    exit(1)
end

exit(0);