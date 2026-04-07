% MNA
try
    run('test_mna1.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_mna1.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_mna2.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_mna2.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_mna3.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_mna3.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_mla1.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_mla1.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_mla2.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_mla2.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_mona1.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_mona1.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_mona2.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_mona2.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_mona3.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_mona3.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_mna_vs_mla.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_mna_vs_mla.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_mna_vs_mona.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_mna_vs_mona.m', e.identifier, e.message);
    exit(1)
end

exit(0)