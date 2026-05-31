function values = postprocess_mechanical(evalSpace, u, type)
    arguments
        evalSpace  
        % only static for now u (ndof x 1)
        u (:,1) double
        type {mustBeMember(type, ["Displacement", "DisplacementX", "DisplacementY", "Strain"])}
    end
    uel = u(evalSpace.connectivity);

    switch type
        case "Displacement"
            values = reshape(sqrt(sum(sum(evalSpace.shape_functions.*permute(uel, [3,4,1,2]), 3).^2, 1)), [], 1);
        case "DisplacementX"
            values = reshape(sum(evalSpace.shape_functions(1,:,:,:).*permute(uel(:,:,1), [3,4,1,2]), 3), [], 1);
        case "DisplacementY"
            values = reshape(sum(evalSpace.shape_functions(2,:,:,:).*permute(uel(:,:,2), [3,4,1,2]), 3), [], 1);
        case "Strain"
            npts = size(evalSpace.shape_functions, 4);
            values = zeros(3, npts);
            % eps_xx
            values(1,:) = sum(evalSpace.shape_function_gradients(1,1,:,:,:).*permute(uel(:,:,1), [3,4,5,1,2]), 4);
            % eps_yy
            values(2,:) = sum(evalSpace.shape_function_gradients(2,2,:,:,:).*permute(uel(:,:,2), [3,4,5,1,2]), 4);
            % gamma_xy = 2*epx_xy 
            values(3,:) = sum(evalSpace.shape_function_gradients(1,2,:,:,:).*permute(uel(:,:,1), [3,4,5,1,2]), 4)  + ...
                          sum(evalSpace.shape_function_gradients(2,1,:,:,:).*permute(uel(:,:,2), [3,4,5,1,2]), 4);
    end
end