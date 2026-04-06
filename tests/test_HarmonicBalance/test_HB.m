try
    run('test_HarmonicBalance1.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_HarmonicBalance1.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_HarmonicBalance2.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_HarmonicBalance2.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_HarmonicBalance3.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_HarmonicBalance3.m', e.identifier, e.message);
    exit(1)
end

exit(0)