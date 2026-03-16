function values = postprocess_magnetic(evalSpace, a, type)
    arguments
        evalSpace  
        a
        type {mustBeMember(type, ["Az", "Bx", "By", "Bmag"])}
    end
    aEl = zeros([size(evalSpace.connectivity), size(a, 2)]);
    nel = size(evalSpace.connectivity, 2);
    for iel = 1:nel
        aEl(:, iel, :) = a(evalSpace.connectivity(:, iel), :);
    end

    switch type
        case "Az"
            values = permute(sum(evalSpace.shape_functions.*permute(aEl, [4,1,2,3]), 2), [3,4,1,2]);
        case "Bx"
            values = permute(sum(evalSpace.shape_function_gradients(2,:,:,:).*permute(aEl, [4,5,1,2,3]), 3), [4,5,1,2,3]);
        case "By"
            values = -permute(sum(evalSpace.shape_function_gradients(1,:,:,:).*permute(aEl, [4,5,1,2,3]), 3), [4,5,1,2,3]);
        case "Bmag"
            values = permute(sum(sum(evalSpace.shape_function_gradients.*permute(aEl, [4,5,1,2,3]), 3).^2, 1).^0.5, [4,5,1,2,3]);
    end
end