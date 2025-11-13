function [controlPoints, surfaceModified] = test_modify_surface(srf, space_geo_mp, ndof, args)
    arguments
        srf
        space_geo_mp
        ndof
        args.Numbers = [];
        args.Dimensions = [];
        args.Change = [];
    end

    controlPoints = zeros(ndof, 4);
    for iSrf  = 1:numel(srf)
        ind_loc = space_geo_mp.gnum{iSrf};
        controlPoints(ind_loc, 1) = reshape(srf(iSrf).coefs(1, :, :, :)./srf(iSrf).coefs(4, :, :, :), [], 1);
        controlPoints(ind_loc, 2) = reshape(srf(iSrf).coefs(2, :, :, :)./srf(iSrf).coefs(4, :, :, :), [], 1);
        controlPoints(ind_loc, 3) = reshape(srf(iSrf).coefs(3, :, :, :)./srf(iSrf).coefs(4, :, :, :), [], 1);
        controlPoints(ind_loc, 4) = reshape(srf(iSrf).coefs(4, :, :, :), [], 1);
    end
    % apply modifications if any
    for iMod = 1:numel(args.Numbers)
        controlPoints(args.Numbers(iMod), args.Dimensions(iMod)) = controlPoints(args.Numbers(iMod), args.Dimensions(iMod)) + args.Change(iMod);
    end
    % return new surfaces if needed
    if nargout == 2
        surfaceModified = srf;
        for iSrf  = 1:numel(srf)
            ind_loc = space_geo_mp.gnum{iSrf};
            surfaceModified(iSrf).coefs(1, :, :, :) = reshape(controlPoints(ind_loc, 1).*controlPoints(ind_loc, 4), srf(iSrf).number);
            surfaceModified(iSrf).coefs(2, :, :, :) = reshape(controlPoints(ind_loc, 2).*controlPoints(ind_loc, 4), srf(iSrf).number);
            surfaceModified(iSrf).coefs(3, :, :, :) = reshape(controlPoints(ind_loc, 3).*controlPoints(ind_loc, 4), srf(iSrf).number);
        end
    end
end