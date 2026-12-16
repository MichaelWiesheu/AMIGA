function lines = processFEMM_arcsegments(nodes, arcs, points, tol)
    arguments
        nodes 
        arcs 
        points
        tol = 1e-10;
    end
    lines = [];

    for iSeg = 1:size(arcs, 1)
        p1 = points(arcs(iSeg,1), 1:2);
        p2 = points(arcs(iSeg,2), 1:2);
        alpha = arcs(iSeg, 3);
        
        mid = 0.5*(p1+p2);
        secant = p2 - p1;
        nArc = [-secant(2), secant(1)];
        nArc = nArc/vecnorm(nArc);
        dMid = vecnorm(secant);
        R = dMid/(2*sind(alpha/2));
        l = sqrt(R.^2 - (dMid/2).^2);
        center = mid + l*nArc; % Centre of circle point
        % rotate to reference frame
        phi = atan2(-nArc(2), -nArc(1));
        Rmat = [cos(phi), -sin(phi); sin(phi), cos(phi)];
        v1 = (p1 - center)*Rmat;
        v2 = (p2 - center)*Rmat;
        a1 = atan2(v1(2), v1(1));
        a2 = atan2(v2(2), v2(1));

        Rnodes = vecnorm(nodes - center, 2, 2);
        nodesRotate = (nodes-center)*Rmat;
        angles = atan2(nodesRotate(:,2), nodesRotate(:,1));

        onLineInd = find(angles>a1-tol & angles < a2+tol & abs(R-Rnodes)<tol);
        anglesOnLine = angles(onLineInd);
        [~, indSort] = sort(anglesOnLine);
        onLineInd =  onLineInd(indSort);

        lines = [lines; [onLineInd(1:end-1), onLineInd(2:end), repmat(iSeg, numel(onLineInd)-1, 1)]];
    end
end