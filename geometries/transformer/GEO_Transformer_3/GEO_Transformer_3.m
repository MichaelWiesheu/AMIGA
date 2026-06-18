% GEO_Transformer_3: simple three-phase transformer model
% 
%   [srf, regions, boundaries, params] = GEO_Transformer_3(params);
%
% INPUT:
%
%   params:          name-value pairs for parameters
%
% OUTPUT:
%
%   srf:             struct array containing NURBS information for each patch
%   regions:         struct with region names and corresponding region numbers
%   boundaries:      struct with boundary names, again containing a struct with patch nummers and respective sides
%   params:          struct with summarized parameters used for the geometry
%
% Copyright (C) 2026 Michael Wiesheu
%
%    This program is free software: you can redistribute it and/or modify
%    it under the terms of the GNU General Public License as published by
%    the Free Software Foundation, either version 3 of the License, or
%    (at your option) any later version.

%    This program is distributed in the hope that it will be useful, 
%    but WITHOUT ANY WARRANTY; without even the implied warranty of
%    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
%    GNU General Public License for more details.
%
%    You should have received a copy of the GNU General Public License
%    along with this program.  If not, see <http://www.gnu.org/licenses/>.

function [srf, regions, boundaries, params] = GEO_Transformer_3(params)
    arguments
        params.preview (1,1) logical = true;
        params.L1 = 30e-3;
        params.L2 = 21e-3;
        params.L3 = 63e-3;
        params.L4 = 54e-3;
        params.H1 = 105e-3;
        params.H2 = 15e-3;
        params.H3 = 30e-3;
        params.H4 = 75e-3;
        params.Symmetry {mustBeMember(params.Symmetry, [1,2])} = 2;
    end
    
    L1 = params.L1; L2 = params.L2; L3 = params.L3; L4 = params.L4;
    H1 = params.H1; H2 = params.H2; H3 = params.H3; H4 = params.H4;

    n_patches = 0;

    widths = [0,L4,L2,L1,L2,L3,L2,L1,L2,L3,L2,L1,L2,L4];
    cumWidths = cumsum(widths);
    cumWidths = cumWidths - cumWidths(end)/2; % center
    heights = [0,H1,H2,H3,H4];
    cumHeights = cumsum(heights);
    
    for Hs = 1:numel(heights)
        for Ws = 1:numel(widths)
            point{Ws+(Hs-1)*numel(widths)} = [cumWidths(Ws), cumHeights(Hs)];
        end
    end

    temp = struct ('form', '', 'dim', 4, 'number', [], 'coefs', [], ...
               'knots', [], 'order', []);
    srf = temp([]);

    for Hs = 1:numel(heights)-1
        for Ws = 1:numel(widths)-1
            addPatch([Ws+(Hs-1)*numel(widths), Ws+1+(Hs-1)*numel(widths), ...
                Ws+(Hs)*numel(widths), Ws+1+(Hs)*numel(widths)])
        end
    end
 
    % Patch definitions
    regions.Iron = [3,7,11,16,20,24,29:37];
    regions.Air = [1,5,9,13,14,15,17:19,21:23,25,26,27,28,38,39,40:52];
    regions.Phase1up = [2];
    regions.Phase1down = [4];
    regions.Phase2up = [6];
    regions.Phase2down = [8];
    regions.Phase3up = [10];
    regions.Phase3down = [12];

    boundaries.Dirichlet.patches = [1,13,14,26,27,39,40,40:52,52];
    boundaries.Dirichlet.sides = [1,2,1,2,1,2,1,repmat(4,1,13),2];

    if params.Symmetry == 1
        nsrf = numel(srf);
        mirrory = eye(4);
        mirrory(2,2) = -1;
        for iSrf = 1:nsrf
            srf(end+1) = nrbtform(srf(iSrf), mirrory);
        end
        regions.Iron = [regions.Iron, regions.Iron+nsrf];
        regions.Air = [regions.Air, regions.Air+nsrf];
        regions.Phase1up = [regions.Phase1up, regions.Phase1up+nsrf];
        regions.Phase1down = [regions.Phase1down, regions.Phase1down+nsrf];
        regions.Phase2up = [regions.Phase2up, regions.Phase2up+nsrf];
        regions.Phase2down = [regions.Phase2down, regions.Phase2down+nsrf];
        regions.Phase3up = [regions.Phase3up, regions.Phase3up+nsrf];
        regions.Phase3down = [regions.Phase3down, regions.Phase3down+nsrf];

        boundaries.Dirichlet.patches = [boundaries.Dirichlet.patches, boundaries.Dirichlet.patches+nsrf];
        boundaries.Dirichlet.sides = [boundaries.Dirichlet.sides, boundaries.Dirichlet.sides];
    end
    
    if (params.preview)
        preview_nurbs(srf, regions)
        % for iPoint = 1:numel(point)
        %     scatter(point{iPoint}(1),point{iPoint}(2), "black", "filled");
        %     text(point{iPoint}(1)+0.001,point{iPoint}(2), string(iPoint))
        % end
    end

    function addPatch(points)
        srf(end+1) = nrb4surf(point{points(1)}, point{points(2)}, point{points(3)}, point{points(4)});
        n_patches = n_patches + 1;
    end
end
