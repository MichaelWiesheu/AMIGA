% GEO_HorseshoeMagnet_1: simple magnet geometry for testing purposes
%
%   [srf, regions, boundaries, params] = GEO_HorseshoeMagnet_1(params);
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

function [srf, regions, boundaries, params] = GEO_HorseshoeMagnet_1(params)
    arguments
        params.preview (1,1) logical = true;
        params.AirPadding = 2e-2;
        params.AirGapWidth = 2e-2;
        params.MagnetWidth = 5e-2;
        params.MagnetHeight = 2e-2;
        params.IronHeight = 5e-2;
        params.IronWidth = 2e-2;
    end
    
    n_patches = 0;
    widths = [0, params.AirPadding, params.IronWidth, params.MagnetWidth, params.AirGapWidth, params.IronWidth, params.AirPadding];
    cumWidths = cumsum(widths);
    heights = [0, params.AirPadding, params.MagnetHeight, params.IronHeight, params.MagnetHeight, params.AirPadding];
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
    
    % region definitions
    regions.Air = [1:6, 7, 10, 12, 13, 15, 16, 18, 19, 22, 24, 25:30];
    regions.Iron = [8, 11, 14, 17, 20, 23];
    regions.MagnetLeft = 9;
    regions.MagnetRight = 21;
    % boundary definitions
    boundaries.Dirichlet.patches = [1,1,2,3,4,5,6,6,7,12,13,18,19,24,25,25,26,27,28,29,30,30];
    boundaries.Dirichlet.sides = [1,3,3,3,3,3,2,3,1,2,1,2,1,2,1,4,4,4,4,4,2,4];
    
    if (params.preview)
        preview_nurbs(srf, regions);
    
        % for i = 1:numel(point)
        %     scatter(point{i}(1), point{i}(2), "black", "filled");
        %     text(point{i}(1)+0.001, point{i}(2), string(i))
        % end
    end

    function addPatch(points)
        srf(end+1) = nrb4surf(point{points(1)}, point{points(2)}, point{points(3)}, point{points(4)});
        n_patches = n_patches + 1;
    end
end