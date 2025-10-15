% MNA
try
    run('test_mna1.m')
catch
    disp(['An error has been found in', 'test_mna1.m'])
    exit(1)
end

try
    run('test_mna2.m')
catch
    disp(['An error has been found in', 'test_mna2.m'])
    exit(1)
end

% MLA
try
    run('test_mla1.m')
catch
    disp(['An error has been found in', 'test_mla1.m'])
    exit(1)
end

try
    run('test_mla2.m')
catch
    disp(['An error has been found in', 'test_mla2.m'])
    exit(1)
end

try
    run('test_mona1.m')
catch
    disp(['An error has been found in', 'test_mona1.m'])
    exit(1)
end

try
    run('test_mona2.m')
catch
    disp(['An error has been found in', 'test_mona2.m'])
    exit(1)
end

% MLA/MNA
try
    run('test_mna_vs_mla.m')
catch
    disp(['An error has been found in', 'test_mna_vs_mla.m'])
    exit(1)
end

exit(0)