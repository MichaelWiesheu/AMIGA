function [space, mesh, space_geo, space_geo_connectivity] = test_generate_spaces(srf, args)
    arguments
        srf 
        args.Subdivisions = [5,5];
        args.DegreeFunctions = [2,2];
        args.DegreeQuadrature = [3,3];
    end

    [geometry, Boundaries, Interfaces, ~, BoundaryInterfaces] = mp_geo_load(srf);
    NumberGeometries = numel(geometry);
    meshes = cell (1, NumberGeometries);
    spaces  = cell (1, NumberGeometries);
    spaces_geo = cell (1, NumberGeometries);
    % create space partition and form functions
    for iptc = 1:NumberGeometries
        [knots, zeta] = kntrefine (geometry(iptc).nurbs.knots, args.Subdivisions, args.DegreeFunctions, args.DegreeFunctions-1);
        rule      = msh_gauss_nodes (args.DegreeQuadrature);
        [qn, qw]  = msh_set_quad_nodes (zeta, rule);
        meshes{iptc} = msh_cartesian (zeta, qn, qw, geometry(iptc));
        spaces{iptc}  = sp_bspline (knots, args.DegreeFunctions, meshes{iptc});
        if nargout >= 3
            spaces_geo{iptc} = sp_nurbs(geometry(iptc).nurbs, meshes{iptc});
        end
    end
    msh_mp = msh_multipatch(meshes, Boundaries);
    space_mp  = sp_multipatch(spaces, msh_mp, Interfaces, BoundaryInterfaces);
    if nargout >= 3
        space_mp_geo = sp_multipatch(spaces_geo, msh_mp, Interfaces, BoundaryInterfaces);
    end

    mshEval = cell (1, NumberGeometries);
    spaceEval  = cell (1, NumberGeometries);
    spaceEvalGeo = cell (1, NumberGeometries);
    for iPatch = 1:NumberGeometries
        mshEval{iPatch} = msh_precompute(msh_mp.msh_patch{iPatch});
        spaceEval{iPatch}  = sp_precompute(space_mp.sp_patch{iPatch}, mshEval{iPatch}, 'gradient', true);
        if nargout >= 3
        spaceEvalGeo{iPatch}  = sp_precompute(space_mp_geo.sp_patch{iPatch}, mshEval{iPatch}, 'value', true, 'gradient', true);
        end
    end
    space = SPACE_2D(spaceEval, space_mp.gnum, 1);
    mesh = MESH_2D(mshEval);
    if nargout >= 3
        space_geo = SPACE_2D(spaceEvalGeo, space_mp_geo.gnum, 1);
        space_geo_connectivity = space_mp_geo.gnum;
    end
end


