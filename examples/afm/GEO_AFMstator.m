function [srf, regions, boundaries, params] = GEO_AFMstator(params)
    arguments
        params.preview (1,1) logical = true;
        params.NS = 18;
        params.DSS = 42e-03;
        params.DSY = 7e-03;
        params.Rav = 70.5e-03;
        params.WSS = 12e-03;
        params.tta = 25*pi/180;
        params.BS0 = 6e-03;
        params.HS0 = 1e-03;
        params.PT = 0.5e-03;
        params.G = 1e-03;
        params.BW0 =  1e-03;
        
    end

    % auxiliar variables

    hs1 = params.HS0 +(params.WSS - params.BS0)*tan(params.tta/2); %y3
    wst = ((2*pi*params.Rav)/params.NS) - params.WSS;
    wshoe = ((2*pi*params.Rav)/params.NS) - params.BS0;
    x1 = wshoe/2;
    y1 = params.G/2;
    dc =  params.DSS - hs1 - 2*params.PT;
    wc = (params.WSS - 2*params.PT - params.BW0)/2;
    aux = tan(params.tta)*((wshoe-wst)/2);
    aux2 = (wshoe - wst)/2;
    y2 = hs1 - aux;
    x3 = wst/2;
    x4 = x3 + params.PT;
    y4 = hs1 + params.PT;
    x5 = x4 + wc;
    x6 = x5+ params.BW0;
    y5 = y4 + dc;
    y6 = y5 + params.PT;
    y7 = y1 + params.DSS + params.DSY;
    aux3 = wshoe +params.BS0; 

    srf(1) = nrb4surf([0,0], [x1, 0], [0, -params.G/2], [x1,-params.G/2 ]);
    srf(2) = nrb4surf([0,-params.G/2], [x1, -params.G/2], [0, -y2-y1], [x1, -y2-y1]);
    srf(3) = nrb4surf([0,-y2-y1], [x1, -y2-y1], [0, -hs1-y1], [x3, -hs1-y1]);
    srf(4) = nrb4surf([0,-hs1-y1], [x3, -hs1-y1], [0, -y7-y1], [x3, -y6-y1]);
    srf(5) = nrb4surf([x3, -y6-y1], [x5, -y6-y1], [0, -y7-y1], [x5, -y7-y1]);
    srf(6) = nrb4surf([x5, -y6-y1], [x6, -y6-y1], [x5, -y7-y1], [x6, -y7-y1]);
    srf(7) = nrb4surf([x6, -y6-y1], [x6 + wc + params.PT, -y6-y1], [x6, -y7-y1], [x6 +  wc+ wst/2 + params.PT, -y7-y1]);
    srf(8) = nrb4surf([x3,-hs1-y1], [x1, -y2-y1], [x4, -hs1-y1-params.PT], [x5,-hs1-y1-params.PT]); % usar como ref para coil
    srf(9) = nrb4surf([x3,-hs1-y1], [x4, -hs1-y1-params.PT], [x3, -y6-y1], [x4,-y6-y1 + params.PT]);
    srf(10) = nrb4surf([x4,-y6-y1 + params.PT], [x5, -y6-y1 + params.PT], [x3, -y6-y1], [x5,-y6-y1]);
    srf(11) = nrb4surf([x5,-y6-y1 + params.PT], [x6, -y6-y1 + params.PT], [x5, -y6-y1], [x6,-y6-y1]);
    srf(12) = nrb4surf([x6,-y6-y1 + params.PT], [x6 + wc, -y6-y1 + params.PT], [x6, -y6-y1], [x6 + wc + params.PT,-y6-y1]);
    srf(13) = nrb4surf([x1,0], [x1 + params.BS0, 0], [x1, -params.G/2], [x1 + params.BS0,-params.G/2 ]);
    srf(14) = nrb4surf([x1,-y1], [x1 + params.BS0, -y1], [x1, -y1-y2], [x1 + params.BS0,-y1-y2]);
    srf(15) = nrb4surf([x1,-y1-y2], [x1 + params.BS0, -y1-y2], [x5, -hs1-y1-params.PT], [x6,-hs1-y1-params.PT]);
    srf(16) = nrb4surf([x1 + params.BS0, -y1-y2], [x1 + params.BS0 + aux2, -hs1-y1], [x6,-hs1-y1-params.PT], [x1 + params.BS0 + aux2 - params.PT,-hs1-y1-params.PT]);
    srf(17) = nrb4surf([x1 + params.BS0 + aux2 - params.PT,-hs1-y1-params.PT], [x1 + params.BS0 + aux2, -hs1-y1], [x1 + params.BS0 + aux2 - params.PT,-hs1-y1-params.PT - dc], [x1 + params.BS0 + aux2, -hs1-y1-params.PT - dc - params.PT]);
    srf(18) = nrb4surf([x1 + params.BS0, -y1-y2], [x1 + params.BS0 + wshoe/2, -y1-y2], [x1 + params.BS0 + aux2, -hs1-y1], [x1 + params.BS0 + wshoe/2,-hs1-y1]);
    srf(20) = nrb4surf([x1 + params.BS0, -y1], [x1 + params.BS0 + wshoe/2, -y1], [x1 + params.BS0, -y2-y1], [x1 + params.BS0 + wshoe/2,-y2-y1]);

    srf(21) = nrb4surf([x1 + params.BS0 + aux2, -hs1-y1], [x1 + params.BS0 + wshoe/2,-hs1-y1], [x1 + params.BS0 + aux2, -y6-y1], [x1 + params.BS0 + wshoe/2,-y7-y1]);

    srf(19) = nrb4surf([x1 + params.BS0, 0], [x1 + params.BS0 + wshoe/2, 0], [x1 + params.BS0 , -y1], [x1 + params.BS0 + wshoe/2,-y1]);
    % coils
    srf(22) = nrb4surf([x4, -y4-y1], [x5, -y4-y1], [x4, -y6-y1 + params.PT], [x5,-y6-y1 + params.PT]);
    srf(23) = nrb4surf([x6, -y4-y1], [x6 + wc, -y4-y1], [x6, -y6-y1 + params.PT], [x6+wc,-y6-y1 + params.PT]);
    % end coils
    srf(24) = nrb4surf([x5, -y4-y1], [x6, -y4-y1], [x5, -y6-y1 + params.PT], [x6,-y6-y1 + params.PT]);

    % Regions
    regionsInit.Air = [1,8,9,10,11,12,13,14,15,16,17,19,24];
    regionsInit.Iron = [2,3,4,5,6,7,18,20,21];
    regionsInit.Copper1 = [22];
    regionsInit.Copper2 = [23];
    regions = regionsInit;

    % Boundaries
    boundariesInit.Dirichlet.patches = [5,6,7];
    boundariesInit.Dirichlet.sides = [4,4,4];
    boundariesInit.Coupling.patches = [1,13,19];
    boundariesInit.Coupling.sides = [3,3,3];
    boundaries = boundariesInit;

    nsrf = numel(srf);

   
    for islots = 1:params.NS-1
        xshift = diag(ones(4,1));
        xshift(1,4) = (aux3)*islots;

        for iSrf = 1:nsrf
            srf(iSrf+nsrf*islots) = nrbtform(srf(iSrf), xshift);
        end
        regions.Air = [regions.Air, regionsInit.Air + nsrf*islots];
        regions.Iron = [regions.Iron, regionsInit.Iron + nsrf*islots];
        regions.("Copper1"+num2str(islots+1)) = regionsInit.Copper1 + nsrf*islots;
        regions.("Copper2"+num2str(islots+1)) = regionsInit.Copper2 + nsrf*islots;

        boundaries.Dirichlet.sides = [boundaries.Dirichlet.sides, boundariesInit.Dirichlet.sides];
        boundaries.Dirichlet.patches = [boundaries.Dirichlet.patches, boundariesInit.Dirichlet.patches+nsrf*islots];
        boundaries.Coupling.sides = [boundaries.Coupling.sides, boundariesInit.Coupling.sides];
        boundaries.Coupling.patches = [boundaries.Coupling.patches, boundariesInit.Coupling.patches+nsrf*islots];
    end
    

    nsrf = numel(srf);
    boundaries.Periodic1.patches = [1,2,3,4];
    %boundaries.Periodic1.sides = [3,3,3,3];
    boundaries.Periodic1.sides = [1,1,1,1];
    boundaries.Periodic2.patches = nsrf - [5,4,6,3];
    boundaries.Periodic2.sides = [2,2,2,2];

    if (params.preview)
        preview_nurbs(srf, regions);
    end
end