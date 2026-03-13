% Circuit Examples
try
    run('../examples/circuit/ex_circuit1.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'ex_circuit1.m', e.identifier, e.message);
    exit(1)
end

try
    run('../examples/circuit/ex_circuit2.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'ex_circuit2.m', e.identifier, e.message);
    exit(1)
end

try
    run('../examples/circuit/ex_circuit3.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'ex_circuit3.m', e.identifier, e.message);
    exit(1)
end

try
    run('../examples/circuit/ex_circuit4.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'ex_circuit4.m', e.identifier, e.message);
    exit(1)
end

try
    run('../examples/circuit/ex_circuit5.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'ex_circuit5.m', e.identifier, e.message);
    exit(1)
end
