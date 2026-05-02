function values = postprocess_thermal(evalSpace, t, type)
    arguments
        evalSpace  
        t
        type {mustBeMember(type, ["T"])}
    end
    nt = size(t, 2);
    tEl = zeros([size(evalSpace.connectivity), nt]);
    nel = size(evalSpace.connectivity, 2);
    for iel = 1:nel
        tEl(:, iel, :) = t(evalSpace.connectivity(:, iel), :);
    end

    switch type
        case "T"
            values = reshape(sum(evalSpace.shape_functions.*permute(tEl, [4,1,2,3]), 2), [], nt);
    end
end