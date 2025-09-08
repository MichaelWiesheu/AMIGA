function [srf, regions, boundaries, params] = GEO_Test(params)
    arguments
        params.preview (1,1) logical = true;
        % Standard parameters
        params.a = 1;
        params.b = 1;
        params.r = 3;
        params.phi = pi/4;
    end

    srf(1) = nrb4surf([0,0], [params.a^2, 0], [0, params.b], [params.a^2, params.b]);
    xcirc = params.a^2 - params.b/tan(params.phi);
    srf(2) = nrbruled(nrbline([params.a^2, 0], [params.a^2, params.b]), nrbcirc(params.r, [xcirc, 0], 0, params.phi));

    p0 = nrbeval(nrbextract(srf(2), 2), 0);
    p1 = nrbeval(nrbextract(srf(2), 2), 1);

    srf(3) = nrbruled(nrbline([0, params.b], [0, p1(2)]), nrbline(p0, p1));

    for i = 1:numel(srf)
        srf(i) = nrbdegelev(srf(i), [3,3] - srf(i).order);
    end

    regions.Iron = 1;
    regions.Magnets = 2;
    regions.Air = 3;

    boundaries.Dirichlet.patches = [1,2,3,3];
    boundaries.Dirichlet.sides = [1,4,2,3];
    boundaries.Neumann.patches = [1,2];
    boundaries.Neumann.sides = [3,1];
    

    if (params.preview)
        preview_nurbs(srf, regions);
    end
end
