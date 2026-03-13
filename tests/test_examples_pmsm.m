% PMSM Examples
try
    run('../examples/pmsm/ex_pmsm1/ex_pmsm1.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'ex_pmsm1.m', e.identifier, e.message);
    exit(1)
end

try
    run('../examples/pmsm/ex_pmsm2/ex_pmsm2_iga.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'ex_pmsm2_iga.m', e.identifier, e.message);
    exit(1)
end

try
    run('../examples/pmsm/ex_pmsm2/ex_pmsm2_fem.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'ex_pmsm2_fem.m', e.identifier, e.message);
    exit(1)
end

try
    run('../examples/pmsm/ex_pmsm3/ex_pmsm3.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'ex_pmsm3.m', e.identifier, e.message);
    exit(1)
end

try
    run('../examples/pmsm/ex_pmsm4/ex_pmsm4.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'ex_pmsm4.m', e.identifier, e.message);
    exit(1)
end

try
    run('../examples/pmsm/ex_pmsm5/ex_pmsm5.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'ex_pmsm5.m', e.identifier, e.message);
    exit(1)
end

try
    run('../examples/pmsm/ex_pmsm5/ex_pmsm5a.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s', 'ex_pmsm5a.m', e.identifier, e.message);
    exit(1)
end


exit(0);