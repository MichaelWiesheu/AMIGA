function values = postprocess_thermal(evalSpace, a, type)
    arguments
        evalSpace  
        a
        type {mustBeMember(type, ["T"])}
    end
    nt = size(a, 2);
    aEl = zeros([size(evalSpace.connectivity), nt]);
    nel = size(evalSpace.connectivity, 2);
    for iel = 1:nel
        aEl(:, iel, :) = a(evalSpace.connectivity(:, iel), :);
    end

    switch type
        case "T"
            values = reshape(sum(evalSpace.shape_functions.*permute(aEl, [4,1,2,3]), 2), [], nt);
    end
end