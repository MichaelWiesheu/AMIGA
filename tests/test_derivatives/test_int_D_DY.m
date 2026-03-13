try
    run('test_int_D_DY/test_du_delu.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_du_delu.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_int_D_DY/test_int_d_du_gradu_u_nu_gradv.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_int_d_du_gradu_u_nu_gradv.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_int_D_DY/test_int_D_DY_DP_gradu_u_nu_gradv_v.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_int_D_DY_DP_gradu_u_nu_gradv_v.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_int_D_DY/test_int_D_DY_DY_gradu_u_nu_gradv_v.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_int_D_DY_DY_gradu_u_nu_gradv_v.m', e.identifier, e.message);
    exit(1)
end

exit(0);