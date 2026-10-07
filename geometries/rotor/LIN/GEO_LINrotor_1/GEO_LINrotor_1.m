% GEO_LINrotor_1: rotor geometry for a linear motor
%
%   [srf, regions, boundaries, params] = GEO_LINrotor_1(params);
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
% Copyright (C) 2026 Cecilia Pagnozzi do Nascimento, Michael Wiesheu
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

function [srf, regions, boundaries, params] = GEO_LINrotor_1(params)
    arguments
        params.POLES = 10;
        params.Symmetry = 2;
        params.preview (1,1) logical = true;

        params.PW = 45e-3;          % Pole Width
        params.MW = 40e-3;          % Magnet Width
        params.MH = 6e-3;           % Magnet Height
        params.RYH = 6e-3;          % Rotor Yoke Height
        params.NH = 1e-3;           % Notch Height
        params.AGW = 1e-3;          % Air Gap Width
    end

    w1 = (params.PW - params.MW)/2;
    w2 = w1 + params.MW;
    w3 = params.PW;
    h1 = params.AGW/2;
    h2 = h1 + params.MH - params.NH;
    h3 = h1 + params.MH;
    h4 = h1 + params.MH + params.RYH;

    srf(1) = nrb4surf([0,0], [w1, 0], [0, h1], [w1, h1]);
    srf(2) = nrb4surf([0, h1], [w1, h1], [0, h2], [w1, h2]);
    srf(3) = nrb4surf([0, h2], [w1, h2], [0, h3], [w1, h3]);
    srf(4) = nrb4surf([0, h3], [w1, h3], [0, h4], [w1, h4]);

    srf(5) = nrb4surf([w1,0], [w2, 0], [w1, h1], [w2, h1]);
    srf(6) = nrb4surf([w1, h1], [w2, h1], [w1, h2], [w2, h2]);
    srf(7) = nrb4surf([w1, h2], [w2, h2], [w1, h3], [w2, h3]);
    srf(8) = nrb4surf([w1, h3], [w2, h3], [w1, h4], [w2, h4]);

    srf(9) = nrb4surf([w2,0], [w3, 0], [w2, h1], [w3, h1]);
    srf(10) = nrb4surf([w2, h1], [w3, h1], [w2, h2], [w3, h2]);
    srf(11) = nrb4surf([w2, h2], [w3, h2], [w2, h3], [w3, h3]);
    srf(12) = nrb4surf([w2, h3], [w3, h3], [w2, h4], [w3, h4]);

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
    for iPoles = 1:params.POLES/params.Symmetry-1
        xshift = eye(4);
        xshift(1,4) = params.PW*iPoles;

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