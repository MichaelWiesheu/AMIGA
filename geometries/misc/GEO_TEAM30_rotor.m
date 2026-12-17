% GEO_TEAM30_rotor: COMPUMAG Team 30 benchmark rotor
%
%   [srf, regions, boundaries, params] = GEO_TEAM30_rotor(params);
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

function [srf, regions, boundaries, params] = GEO_TEAM30_rotor(params)
    arguments
        params.preview (1,1) logical = false;
        params.r0 = 1e-7;
        params.r1 = 2e-2;
        params.r2 = 3e-2;
        params.r3 = 3.2e-2;
        params.r4 = 5.2e-2;
        params.r5 = 5.7e-2;
    end

    r23 = (params.r2+params.r3)/2;
    t1 = deg2rad(22.5);
    t2 = deg2rad(15);
    
    srf(1) = nrbruled(nrbcirc(params.r0, [0,0], -t1, t1), nrbcirc(params.r1, [0,0], -t1, t1));
    srf(2) = nrbruled(nrbcirc(params.r1, [0,0], -t1, t1), nrbcirc(params.r2, [0,0], -t1, t1));
    srf(3) = nrbruled(nrbcirc(params.r2, [0,0], -t1, t1), nrbcirc(r23, [0,0], -t1, t1));
    srf(4) = nrbruled(nrbcirc(params.r0, [0,0], t1, t1+t2), nrbcirc(params.r1, [0,0], t1, t1+t2));
    srf(5) = nrbruled(nrbcirc(params.r1, [0,0], t1, t1+t2), nrbcirc(params.r2, [0,0], t1, t1+t2));
    srf(6) = nrbruled(nrbcirc(params.r2, [0,0], t1, t1+t2), nrbcirc(r23, [0,0], t1, t1+t2));
    for iSym = 1:5
        for iSurf = 1:6
            angle = iSym*(2*t1+t2);
            rotMat = vecrotz(angle);
            srf(6*iSym+iSurf) = nrbtform(srf(iSurf), rotMat);
        end
    end

    regions.Steel = 1:3:34;
    regions.Alu = 2:3:35;
    regions.Air = 3:3:36;
    
    boundaries.Dirichlet.patches = 1:3:34;
    boundaries.Dirichlet.sides = repmat(3, 1, 12);
    boundaries.Coupling.patches = 3:3:36;
    boundaries.Coupling.sides = repmat(4, 1, 12);

    if (params.preview)
        preview_nurbs(srf, regions);
    end
end