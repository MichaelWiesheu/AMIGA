% Circuit Examples
try
    run('../examples/circuit/ex_circuit1.m')
catch
    disp(['An error has been found in ', 'ex_circuit1.m'])
    exit(1)
end

try
    run('../examples/circuit/ex_circuit2.m')
catch
    disp(['An error has been found in ', 'ex_circuit2.m'])
    exit(1)
end

try
    run('../examples/circuit/ex_circuit3.m')
catch
    disp(['An error has been found in ', 'ex_circuit3.m'])
    exit(1)
end

try
    run('../examples/circuit/ex_circuit4.m')
catch
    disp(['An error has been found in ', 'ex_circuit4.m'])
    exit(1)
end

% PMSM Examples
% try
%     run('../examples/iga/pmsm/ex_pmsm1.m')
% catch
%     disp(['An error has been found in ', 'ex_pmsm1.m'])
%     exit(1)
% end
% 
% try
%     run('../examples/iga/pmsm/ex_pmsm2.m')
% catch
%     disp(['An error has been found in ', 'ex_pmsm2.m'])
%     exit(1)
% end
% 
% try
%     run('../examples/iga/pmsm/ex_pmsm3.m')
% catch
%     disp(['An error has been found in ', 'ex_motor3.m'])
%     exit(1)
% end
% 
% % Transformer
% try
%     run('../examples/iga/trafo/ex_trafo')
% catch
%     disp(['An error has been found in ', 'ex_trafo.m'])
%     exit(1)
% end
% 
% try
%     run('../examples/iga/trafo/ex_trafo_circuit')
% catch
%     disp(['An error has been found in ', 'ex_trafo_circuit.m'])
%     exit(1)
% end
