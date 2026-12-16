% GEO_HorseshoeMagnet_2: simple magnet/coil geometry for testing purposes.
% replica of 
% Friedrich, L. A. J. (2020). Isogeometric analysis of nonlinear eddy current problems, page 145
% https://doi.org/10.6100/5074ed73-fcec-4a93-8a5c-699abcf6e896
%
%   [srf, regions, boundaries, params] = GEO_HorseshoeMagnet_2(params);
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

function [srf, regions, boundaries, params] = GEO_HorseshoeMagnet_2(params)
    arguments
        params.preview (1,1) logical = true;
        params.Type {mustBeMember(params.Type, ["Magnet", "Coil"])} = "Magnet";
        params.CreateAirGap (1,1) logical = true;
        params.HeightIronBar1 = 2e-2;
        params.HeightIronBar2 = 2e-2;
        params.HeightCoil = 1e-2;
        params.HeightAirGap = 1e-2;
        params.HeightMagnet = 2e-2;
        params.AirPadding = 2e-2;
        params.WidthIronBar = 2e-2;
        params.WidthMagnet = 5e-2;
    end
    
    n_patches = 0;
    widths = [0, params.AirPadding, params.WidthIronBar, params.WidthMagnet, params.WidthIronBar, params.AirPadding];
    cumWidths = cumsum(widths);
    heights = [0, params.AirPadding, params.HeightCoil, params.HeightMagnet, params.HeightCoil, params.HeightIronBar2, params.HeightAirGap, params.HeightIronBar1, params.AirPadding];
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
    regions.Iron = [12,14,17,19,22,24,32,33,34];
    regions.Air = [1:7,9:11,15,16,20,21,23,25,26,28,30,31,35,36:40];
    if params.CreateAirGap
        regions.Air = [regions.Air, 27, 29];
    else
        regions.Iron = [regions.Iron, 27, 29];
    end
    if params.Type == "Magnet" 
        regions.Magnet = 13;
        regions.Air = [regions.Air, 8 ,18];
    else
        regions.Iron = [regions.Iron, 13];
        regions.CoilIn = 8;
        regions.CoilOut = 18;
    end

    % boundary definitions
    boundaries.Dirichlet.patches = [1,1,2,3,4,5,5,6,10,11,15,16,20,21,25,26,30,31,35,36,36,37,38,39,40,40];
    boundaries.Dirichlet.sides = [1,3,3,3,3,2,3,1,2,1,2,1,2,1,2,1,2,1,2,1,4,4,4,4,2,4];

    if (params.preview)
        preview_nurbs(srf, regions);
    
        % for i = 1:numel(boundaries.Dirichlet.patches)
        %     nrbctrlplot(nrbextract(srf(boundaries.Dirichlet.patches(i)), boundaries.Dirichlet.sides(i)))
        % end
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