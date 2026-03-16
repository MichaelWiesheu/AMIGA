function values = postprocess_thermal(evalSpace, a, type)
    arguments
        evalSpace  
        a
        type {mustBeMember(type, ["T"])}
    end
    aEl = zeros([size(evalSpace.connectivity), size(a, 2)]);
    nel = size(evalSpace.connectivity, 2);
    for iel = 1:nel
        aEl(:, iel, :) = a(evalSpace.connectivity(:, iel), :);
    end

    switch type
        case "T"
            values = permute(sum(evalSpace.shape_functions.*permute(aEl, [4,1,2,3]), 2), [3,4,1,2]);
    end
end