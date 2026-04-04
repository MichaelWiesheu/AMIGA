try
    run('test_int_D_DP/test_int_D_DP_ev_C_eu_u.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_int_D_DP_ev_C_eu_u.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_int_D_DP/test_int_D_DP_gradu_nu_gradv_v.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_int_D_DP_gradu_nu_gradv_v.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_int_D_DP/test_int_D_DP_gradu_u_gradv.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_int_D_DP_gradu_u_gradv.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_int_D_DP/test_int_D_DP_gradu_u_gradv_v.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_int_D_DP_gradu_u_gradv_v.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_int_D_DP/test_int_D_DP_gradu_u_nu_gradv.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_int_D_DP_gradu_u_nu_gradv.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_int_D_DP/test_int_D_DP_gradu_u_nu_gradv_v.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_int_D_DP_gradu_u_nu_gradv_v.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_int_D_DP/test_int_D_DP_gradv_Br_bot.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_int_D_DP_gradv_Br_bot.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_int_D_DP/test_int_D_DP_gradv_Hc_bot.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_int_D_DP_gradv_Hc_bot.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_int_D_DP/test_int_D_DP_gradv_v_Br_bot.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_int_D_DP_gradv_v_Br_bot.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_int_D_DP/test_int_D_DP_omega2_r.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_int_D_DP_omega2_r.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_int_D_DP/test_int_D_DP_Omega.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_int_D_DP_Omega.m', e.identifier, e.message);
    exit(1)
end

exit(0);