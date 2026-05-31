% makes GeoPDEs 2D-spaces more efficient

function spaceEval = reorder2Dspaces(spaceEval)
    sizeShp = size(spaceEval.shape_functions);
    if numel(sizeShp) < 4
       sizeShp(4) = 1;
    end
    shape_functions = zeros(sizeShp(1), sizeShp(2), sizeShp(3)/2, sizeShp(4));
    shape_functions(1, :, :, :) = spaceEval.shape_functions(1, :, 1:(end/2), :);
    shape_functions(2, :, :, :) = spaceEval.shape_functions(2, :, (end/2+1):end, :);

    sizeShpGrad = size(spaceEval.shape_function_gradients);    
    if numel(sizeShpGrad) < 5
       sizeShpGrad(5) = 1;
    end
    shape_functions_gradients = zeros(sizeShpGrad(1), sizeShpGrad(2), sizeShpGrad(3), sizeShpGrad(4)/2, sizeShpGrad(5));
    shape_functions_gradients(1, :, :, :, :) = spaceEval.shape_function_gradients(1, :, :, 1:(end/2), :);
    shape_functions_gradients(2, :, :, :, :) = spaceEval.shape_function_gradients(2, :, :, (end/2+1):end, :);

    sizeConnectivity = size(spaceEval.connectivity);
    connectivity = zeros(sizeConnectivity(1)/2, sizeConnectivity(2), 2);
    connectivity(:, :, 1) = spaceEval.connectivity(1:(end/2), :);
    connectivity(:, :, 2) = spaceEval.connectivity((end/2+1):end, :);

    spaceEval.shape_functions = shape_functions;
    spaceEval.shape_function_gradients = shape_functions_gradients;
    spaceEval.connectivity = connectivity;
end

