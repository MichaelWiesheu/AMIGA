try
    run('test_int_D_DY/test_du_delu.m')
catch
    disp(['An error has been found in ', 'test_du_delu.m'])
    exit(1)
end

try
    run('test_int_D_DY/test_int_d_du_gradu_u_nu_gradv.m')
catch
    disp(['An error has been found in ', 'test_int_d_du_gradu_u_nu_gradv.m'])
    exit(1)
end

try
    run('test_int_D_DY/test_int_D_DY_DP_gradu_u_nu_gradv_v.m')
catch
    disp(['An error has been found in ', 'test_int_D_DY_DP_gradu_u_nu_gradv_v.m'])
    exit(1)
end

try
    run('test_int_D_DY/test_int_D_DY_DY_gradu_u_nu_gradv_v.m')
catch
    disp(['An error has been found in ', 'test_int_D_DY_DY_gradu_u_nu_gradv_v.m'])
    exit(1)
end

exit(0);