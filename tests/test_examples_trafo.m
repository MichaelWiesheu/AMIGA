% Transformer Examples
try
    run('../examples/trafo/ex_trafo1/ex_trafo1.m')
catch
    disp(['An error has been found in ', 'ex_trafo1.m'])
    exit(1)
end

try
    run('../examples/trafo/ex_trafo2/ex_trafo2.m')
catch
    disp(['An error has been found in ', 'ex_trafo2.m'])
    exit(1)
end

try
    run('../examples/trafo/ex_trafo3/ex_trafo3.m')
catch
    disp(['An error has been found in ', 'ex_trafo3.m'])
    exit(1)
end

exit(0);