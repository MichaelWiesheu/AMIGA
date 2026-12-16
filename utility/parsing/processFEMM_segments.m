function lines = processFEMM_segments(nodes, segments, points, tol)
    arguments
        nodes 
        segments 
        points 
        tol = 1e-10;
    end
    lines = [];

    for iSeg = 1:size(segments, 1)
        p1 = points(segments(iSeg,1), 1:2);
        p2 = points(segments(iSeg,2), 1:2);
        v = p2-p1;
        lambda = sum((nodes-p1).*v, 2)/vecnorm(v)^2;
        normals = nodes-p1-lambda.*v;
        normals_len = vecnorm(normals,2,2);
        
        onLineInd = find(lambda>-tol & lambda < 1+tol & normals_len<tol);
        lambdaOnLine = lambda(onLineInd);
        [~, indSort] = sort(lambdaOnLine);
        onLineInd =  onLineInd(indSort);

        lines = [lines; [onLineInd(1:end-1), onLineInd(2:end), repmat(iSeg, numel(onLineInd)-1, 1)]];
    end
end