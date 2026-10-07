% GEO_LINstator_1: stator geometry for a linear motor
%
%   [srf, regions, boundaries, params] = GEO_LINstator_1(params);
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

function [srf, regions, boundaries, params] = GEO_LINstator_1(params)
    arguments
        params.preview (1,1) logical = true;
        params.SLOTS = 18;
        params.Symmetry = 2;

        params.AGW = 1e-03;         % Air Gap Width
        params.HY = 7.5e-3;         % Height Yoke
        params.WSO = 6e-3;          % Width Slot Opening
        params.HSO = 1e-3;          % Height Slot Opening
        params.HST = 30e-3;         % Height Stator
        params.LS = 22e-3;          % Length of slot including tooth 
        params.WT = 12e-3;          % Width Tooth
        params.SO = 1e-3;           % Slot offset
    end
    
    WS = params.LS - params.WT; %
    point{1} = [0,0];
    point{2} = [params.LS/2 - params.WSO/2, 0];
    point{3} = [params.LS/2, 0];
    point{4} = [params.LS/2 + params.WSO/2, 0];
    point{5} = [params.LS, 0];
    
    point{6} = [0, -params.AGW/2];
    point{7} = [params.LS/2 - params.WSO/2, -params.AGW/2];
    point{8} = [params.LS/2, -params.AGW/2];
    point{9} = [params.LS/2 + params.WSO/2, -params.AGW/2];
    point{10} = [params.LS, -params.AGW/2];

    point{11} = [params.LS/2 - WS/2, -params.AGW/2 - params.HSO - params.SO];
    point{12} = [params.LS/2 - params.WSO/2, -params.AGW/2 - params.HSO];
    point{13} = [params.LS/2, -params.AGW/2 - params.HSO];
    point{14} = [params.LS/2 + params.WSO/2, -params.AGW/2 - params.HSO];
    point{15} = [params.LS/2 + WS/2, -params.AGW/2 - params.HSO - params.SO];

    y3 = -params.AGW/2 - params.HST + params.HY;
    point{16} = [params.LS/2 - WS/2, y3];
    point{17} = [params.LS/2 - params.WSO/2, y3];
    point{18} = [params.LS/2, y3];
    point{19} = [params.LS/2 + params.WSO/2, y3];
    point{20} = [params.LS/2 + WS/2, y3];

    y4 = -params.AGW/2 - params.HST;
    point{21} = [0, y4];
    point{22} = [params.LS/2 - params.WSO/2, y4];
    point{23} = [params.LS/2, y4];
    point{24} = [params.LS/2 + params.WSO/2, y4];
    point{25} = [params.LS, y4];

    % Upper Air
    srf(1) = nrb4surf(point{6}, point{7}, point{1}, point{2});
    srf(2) = nrb4surf(point{7}, point{8}, point{2}, point{3});
    srf(3) = nrb4surf(point{8}, point{9}, point{3}, point{4});
    srf(4) = nrb4surf(point{9}, point{10}, point{4}, point{5});
    srf(5) = nrb4surf(point{12}, point{13}, point{7}, point{8});
    srf(6) = nrb4surf(point{13}, point{14}, point{8}, point{9});

    % Iron parts
    srf(7) = nrb4surf(point{6}, point{11}, point{7}, point{12});
    srf(8) = nrb4surf(point{21}, point{16}, point{6}, point{11});
    srf(9) = nrb4surf(point{21}, point{22}, point{16}, point{17});
    srf(10) = nrb4surf(point{22}, point{23}, point{17}, point{18});
    srf(11) = nrb4surf(point{23}, point{24}, point{18}, point{19});
    srf(12) = nrb4surf(point{24}, point{25}, point{19}, point{20});
    srf(13) = nrb4surf(point{20}, point{25}, point{15}, point{10});
    srf(14) = nrb4surf(point{14}, point{15}, point{9}, point{10});

    % Slot Left
    srf(15) = nrb4surf(point{16}, point{17}, point{11}, point{12});
    srf(16) = nrb4surf(point{17}, point{18}, point{12}, point{13});
    
    % Slot Right
    srf(17) = nrb4surf(point{18}, point{19}, point{13}, point{14});
    srf(18) = nrb4surf(point{19}, point{20}, point{14}, point{15});
    
    % Regions
    regionsInit.Air = 1:6;
    regionsInit.Iron = 7:14;
    regionsInit.Slot1Left = 15:16;
    regionsInit.Slot1Right = 17:18;
    regions = regionsInit;

    % Boundaries
    boundariesInit.Dirichlet.patches = [9,10,11,12];
    boundariesInit.Dirichlet.sides = [3,3,3,3];
    boundariesInit.Coupling.patches = [1,2,3,4];
    boundariesInit.Coupling.sides = [4,4,4,4];
    boundaries = boundariesInit;

    nsrf = numel(srf);

    for iSlot = 1:params.SLOTS/params.Symmetry-1
        xshift = eye(4);
        xshift(1,4) = params.LS*iSlot;

        for iSrf = 1:nsrf
            srf(iSrf+nsrf*iSlot) = nrbtform(srf(iSrf), xshift);
        end
        regions.Air = [regions.Air, regionsInit.Air + nsrf*iSlot];
        regions.Iron = [regions.Iron, regionsInit.Iron + nsrf*iSlot];
        regions.("Slot"+num2str(iSlot+1)+"Left") = regionsInit.Slot1Left + nsrf*iSlot;
        regions.("Slot"+num2str(iSlot+1)+"Right") = regionsInit.Slot1Right + nsrf*iSlot;

        boundaries.Dirichlet.sides = [boundaries.Dirichlet.sides, boundariesInit.Dirichlet.sides];
        boundaries.Dirichlet.patches = [boundaries.Dirichlet.patches, boundariesInit.Dirichlet.patches+nsrf*iSlot];
        boundaries.Coupling.sides = [boundaries.Coupling.sides, boundariesInit.Coupling.sides];
        boundaries.Coupling.patches = [boundaries.Coupling.patches, boundariesInit.Coupling.patches+nsrf*iSlot];
    end
    
    nsrf = numel(srf);
    boundaries.Periodic1.patches = [1,8];
    boundaries.Periodic1.sides = [1,1];
    boundaries.Periodic2.patches = nsrf - [14,5];
    boundaries.Periodic2.sides = [2,2];

    if (params.preview)
        preview_nurbs(srf, regions);
        % for i = 1:numel(point)
        %     scatter(point{i}(1), point{i}(2), "black", "filled");
        %     text(point{i}(1)+0.001, point{i}(2), string(i))
        % end
    end
end