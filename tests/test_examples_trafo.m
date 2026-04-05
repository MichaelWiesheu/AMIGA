% Transformer Examples
try
    run('../examples/trafo/ex_trafo1/ex_trafo1.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'ex_trafo1.m', e.identifier, e.message);
    exit(1)
end

try
    run('../examples/trafo/ex_trafo2/ex_trafo2.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'ex_trafo2.m', e.identifier, e.message);
    exit(1)
end

try
    run('../examples/trafo/ex_trafo3/ex_trafo3.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'ex_trafo3.m', e.identifier, e.message);
    exit(1)
end

exit(0);