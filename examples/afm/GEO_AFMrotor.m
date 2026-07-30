function [srf, regions, boundaries, params] = GEO_AFMrotor(params)
    arguments
        params.POLES = 10;
        params.preview (1,1) logical = true;

        params.WM = 40.2965e-03;
        params.DM = 6e-03;
        params.DM0 = 1e-03;
        params.DRY = 7e-03;
        params.G = 1e-03;
        params.BM0 = 4e-03;
    end

    aux = params.DM - params.DM0;
    aux2 = params.DRY - params.DM0;
    x1 = params.BM0/2;
    x2 = params.BM0/2 + params.WM;
    x3 = params.BM0 + params.WM;

    srf(1) = nrb4surf([0,0], [params.BM0/2, 0], [0, params.G/2], [params.BM0/2,params.G/2 ]);
    srf(2) = nrb4surf([0, params.G/2], [params.BM0/2, params.G/2], [0, params.G/2 + aux], [params.BM0/2,params.G/2 + aux]);
    srf(3) = nrb4surf([0, params.G/2 + aux], [params.BM0/2, params.G/2 + aux], [0, params.G/2 + aux + params.DM0], [params.BM0/2,params.G/2 + aux + params.DM0]);
    srf(4) = nrb4surf([0, params.G/2 + aux + params.DM0], [params.BM0/2, params.G/2 + aux + params.DM0], [0, params.G/2 + aux + params.DM0 + aux2], [params.BM0/2,params.G/2 + aux + params.DM0 + aux2]);
    srf(5) = nrb4surf([x1,0], [x2, 0], [x1, params.G/2], [x2,params.G/2 ]);
    srf(6) = nrb4surf([x1, params.G/2], [x2, params.G/2], [x1, params.G/2 + aux], [x2,params.G/2 + aux]);
    srf(7) = nrb4surf([x1, params.G/2 + aux], [x2, params.G/2 + aux], [x1, params.G/2 + aux + params.DM0], [x2,params.G/2 + aux + params.DM0]);
    srf(8) = nrb4surf([x1, params.G/2 + aux + params.DM0], [x2, params.G/2 + aux + params.DM0], [x1, params.G/2 + aux + params.DM0 + aux2], [x2,params.G/2 + aux + params.DM0 + aux2]);
    srf(9)= nrb4surf([x2,0], [x3, 0], [x2, params.G/2], [x3,params.G/2 ]);
    srf(10) = nrb4surf([x2, params.G/2], [x3, params.G/2], [x2, params.G/2 + aux], [x3,params.G/2 + aux]);
    srf(11) = nrb4surf([x2, params.G/2 + aux], [x3, params.G/2 + aux], [x2, params.G/2 + aux + params.DM0], [x3,params.G/2 + aux + params.DM0]);
    srf(12) = nrb4surf([x2, params.G/2 + aux + params.DM0], [x3, params.G/2 + aux + params.DM0], [x2, params.G/2 + aux + params.DM0 + aux2], [x3,params.G/2 + aux + params.DM0 + aux2]);
    
    srf(5) = nrbkntins(nrbdegelev(srf(5), [2,0]), {0.1:0.1:0.9, []});
    srf(6) = nrbkntins(nrbdegelev(srf(6), [2,0]), {0.1:0.1:0.9, []});
    srf(7) = nrbkntins(nrbdegelev(srf(7), [2,0]), {0.1:0.1:0.9, []});
    srf(8) = nrbkntins(nrbdegelev(srf(8), [2,0]), {0.1:0.1:0.9, []});

    % Regions
    regionsInit.Air = [1,2,5,9,10];
    regionsInit.Iron = [3,4,8,11,12];
    regionsInit.Magnet1 = [6,7];
    regions = regionsInit;

    % Boundaries
    boundariesInit.Dirichlet.patches = [4,8,12];
    boundariesInit.Dirichlet.sides = [4,4,4];
    boundariesInit.Coupling.patches = [1,5,9];
    boundariesInit.Coupling.sides = [3,3,3];
    boundaries = boundariesInit;

    nsrf = numel(srf);
    for iPoles = 1:params.POLES-1
        xshift = diag(ones(4,1));
        xshift(1,4) = (params.WM + params.BM0)*iPoles;

        for iSrf = 1:nsrf
            srf(iSrf+nsrf*iPoles) = nrbtform(srf(iSrf), xshift);
        end
        regions.Air = [regions.Air, regionsInit.Air + nsrf*iPoles];
        regions.Iron = [regions.Iron, regionsInit.Iron + nsrf*iPoles];
        regions.("Magnet"+num2str(iPoles+1)) = regionsInit.Magnet1 + nsrf*iPoles;

        boundaries.Dirichlet.sides = [boundaries.Dirichlet.sides, boundariesInit.Dirichlet.sides];
        boundaries.Dirichlet.patches = [boundaries.Dirichlet.patches, boundariesInit.Dirichlet.patches+nsrf*iPoles];
        boundaries.Coupling.sides = [boundaries.Coupling.sides, boundariesInit.Coupling.sides];
        boundaries.Coupling.patches = [boundaries.Coupling.patches, boundariesInit.Coupling.patches+nsrf*iPoles];
    end

    nsrf = numel(srf);
    boundaries.Periodic1.patches = [1,2,3,4];
    boundaries.Periodic1.sides = [1,1,1,1];
    boundaries.Periodic2.patches = nsrf - [3,2,1,0];
    boundaries.Periodic2.sides = [2,2,2,2];

    if (params.preview)
        preview_nurbs(srf, regions);
    end
end