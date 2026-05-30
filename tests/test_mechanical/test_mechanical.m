try 
    run("test_mechanical_1.m")
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_mechanical_1.m', e.identifier, e.message);
    exit(1)
end

try 
    run("test_mechanical_2.m")
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_mechanical_2.m', e.identifier, e.message);
    exit(1)
end

try 
    run("test_mechanical_3.m")
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_mechanical_3.m', e.identifier, e.message);
    exit(1)
end

exit(0)