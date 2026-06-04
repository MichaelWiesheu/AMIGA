% GEO_IPMrotor_V_3: Interior Permanent Magnet geometry with V-type magnet positioning
%
%   [srf, regions, boundaries, params, magnetization] = GEO_IPMrotor_V_3(params);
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
%   magnetization:   array with proposed magnetization direction for each magnet region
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

function [srf, regions, boundaries, params, magnetization] = GEO_IPMrotor_V_3(params)
    arguments
        params.preview = true;
        params.POLES = 8;
        params.Symmetry = 8;
        params.REFINEMENT = [0, 0, 4, 0, 1, 0];
    
        params.RRO = 80e-3;             % Rotor Radius Outer
        params.RRI = 26.5e-3;           % Rotor Radius Inner
        params.RAG = 80.5e-3;           % Radius Air Gap
    
        params.DMAG = 20.5e-3;          % Distance Magnet Positioning 
        params.LSLIT1 = 3e-3;           % Air Slit Positioning
        params.LSLIT2 = 4e-3;           % Air Slit Positioning
        params.DSLIT1 = 3.5e-3;         % Air Slit Positioning
        params.DSLIT2 = 3.5e-3;         % Air Slit Positioning
        params.MA = 100;                % Magnet opening Angle
        params.MH = 4.0e-3;             % Magnet Height
        params.MW = 15.0e-3;            % Magnet Width
        params.RS = 1.4e-3;             % Rotor Iron Slit thickness
    end

    % calculated parameters
    motorAngle = 2*pi/params.POLES;
    beta = motorAngle / 2;

    % magnet
    point{1} = [params.RRO-params.DMAG, 0];
    point{2} = [params.RRO-params.DMAG, params.RS/2];
    magVec = [cosd(params.MA/2), sind(params.MA/2)]; % magnet vector
    magVec2 = [-sind(params.MA/2), cosd(params.MA/2)]; % magnet vector

    point{3} = point{2} + params.LSLIT1*magVec;
    point{4} = point{3} + params.MW*magVec;

    point{5} = lineCircleCrosspoint(point{4}, magVec, [0,0], params.RRO - params.DSLIT1);

    point{6} = point{1} - [params.MH/cosd(params.MA/2), 0]; 
    point{7} = point{2} - [params.MH/sind(params.MA/2), 0]; 
    point{8} = point{3} + params.MH*magVec2;
    point{9} = point{4} + params.MH*magVec2;

    L1 = params.DSLIT1;
    L2 = params.DSLIT2;
    L3 = params.LSLIT2;
    R = params.RRO;
    alpha = acos((L3^2 - (R-L2)^2 - (R-L1)^2)/(-2*(R-L1)*(R-L2)));
    angle = atan2(point{5}(2), point{5}(1)) + alpha;
    point{10} = (params.RRO - params.DSLIT2) * [cos(angle), sin(angle)];
    point{11} = vecnorm(point{10})*[cos(beta), sin(beta)];
    point{12} = vecnorm(point{9})*[cos(beta), sin(beta)];
    point{13} = params.RRI*[cos(beta), sin(beta)];
    point{14} = params.RRI*[cos(beta/2), sin(beta/2)];
    point{15} = params.RRI*[1, 0];
    

    a1 = atan2(point{2}(2), point{2}(1));
    a2 = atan2(point{3}(2), point{3}(1));
    a3 = atan2(point{4}(2), point{4}(1));
    a4 = atan2(point{5}(2), point{5}(1));
    a5 = atan2(point{10}(2), point{10}(1));
    a6 = beta;

%     % circs defining the refinement of the motor
    circ1 = nrbcirc(params.RRO, [0, 0], 0, a1);
    circ2 = nrbcirc(params.RRO, [0, 0], a1, a2);
    circ3 = nrbcirc(params.RRO, [0, 0], a2, a3);
    circ4 = nrbcirc(params.RRO, [0, 0], a3, a4);
    circ5 = nrbcirc(params.RRO, [0, 0], a4, a5);
    circ6 = nrbcirc(params.RRO, [0, 0], a5, a6);
    % refine circle as wanted...
    circ1 = nrbrefine1D(circ1, params.REFINEMENT(1));
    circ2 = nrbrefine1D(circ2, params.REFINEMENT(2));
    circ3 = nrbrefine1D(circ3, params.REFINEMENT(3));
    circ4 = nrbrefine1D(circ4, params.REFINEMENT(4));
    circ5 = nrbrefine1D(circ5, params.REFINEMENT(5));
    circ6 = nrbrefine1D(circ6, params.REFINEMENT(6));

    % Hard coded values for air gap, which needs to remain the same
    A1 = 0.1*beta; 
    A2 = 0.2*beta;  
    A3 = 0.5*beta; 
    A4 = 0.6*beta; 
    A5 = 0.8*beta;
    A6 = beta;

    % Air patches
    srf(1) = nrbruled(nrbcirc(params.RAG, [0,0], 0,  A1), circ1);
    srf(2) = nrbruled(nrbcirc(params.RAG, [0,0], A1, A2), circ2);
    srf(3) = nrbruled(nrbcirc(params.RAG, [0,0], A2, A3), circ3);
    srf(4) = nrbruled(nrbcirc(params.RAG, [0,0], A3, A4), circ4);
    srf(5) = nrbruled(nrbcirc(params.RAG, [0,0], A4, A5), circ5);
    srf(6) = nrbruled(nrbcirc(params.RAG, [0,0], A5, A6), circ6);

    % outer iron
    srf(7) = nrbruled(nrbline(point{1}, point{2}), circ1);
    srf(8) = nrbruled(nrbline(point{2}, point{3}), circ2);
    srf(9) = nrbruled(nrbline(point{3}, point{4}), circ3);
    srf(10) = nrbruled(nrbline(point{4}, point{5}), circ4);
    srf(11) = nrbruled(nrbline(point{5}, point{10}), circ5);
    srf(12) = nrbruled(nrbline(point{10}, point{11}), circ6);

    % outer air slit
    u1 = nrbline(point{4}, point{9});
    u2 = nrbextract(srf(11), 3);
    v1 = nrbextract(srf(10), 3);
    v2 = nrbline(point{9}, point{10});
    srf(13) = nrbcoons(u1, u2, v1, v2);
    
    % magnet
    u1 = nrbline(point{3}, point{8});
    u2 = nrbextract(srf(13), 3);
    v1 = nrbextract(srf(9), 3);
    v2 = nrbline(point{8}, point{9});
    srf(14) = nrbcoons(u1, u2, v1, v2);

    % inner air slit
    u1 = nrbline(point{2}, point{7});
    u2 = nrbextract(srf(14), 3);
    v1 = nrbextract(srf(8), 3);
    v2 = nrbline(point{7}, point{8});
    srf(15) = nrbcoons(u1, u2, v1, v2);

    % iron parts
    u1 = nrbline(point{1}, point{6});
    u2 = nrbextract(srf(15), 3);
    v1 = nrbextract(srf(7), 3);
    v2 = nrbline(point{6}, point{7});
    srf(16) = nrbcoons(u1, u2, v1, v2);

    u1 = nrbline(point{9}, point{12});
    u2 = nrbextract(srf(12), 3);
    v1 = nrbextract(srf(13), 2);
    v2 = nrbline(point{12}, point{11});
    srf(17) = nrbcoons(u1, u2, v1, v2);

    u1 = nrbline(point{8}, point{13});
    u2 = nrbextract(srf(17), 3);
    v1 = nrbextract(srf(14), 2);
    v2 = nrbline(point{13}, point{12});
    srf(18) = nrbcoons(u1, u2, v1, v2);

    u1 = nrbline(point{7}, point{14});
    u2 = nrbextract(srf(18), 3);
    v1 = nrbextract(srf(15), 2);
    v2 = nrbcirc(params.RRI, [0,0], beta/2, beta);
    srf(19) = nrbcoons(u1, u2, v1, v2);

    u1 = nrbline(point{6}, point{15});
    u2 = nrbextract(srf(19), 3);
    v1 = nrbextract(srf(16), 2);
    v2 = nrbcirc(params.RRI, [0,0], 0, beta/2);
    srf(20) = nrbcoons(u1, u2, v1, v2);

    % mirror patches
    nsrf = numel(srf);
    mirror = diag(ones(4, 1));
    mirror(2, 2) = -1;
    for iSrf = 1:nsrf
        srf(nsrf+iSrf) = nrbtform(srf(iSrf), mirror);
    end
    % Rotate again by half a slot and upward facing
    nsrf = numel(srf);
    for iSrf = 1:nsrf
        srf(iSrf) = nrbtform(srf(iSrf), vecrotz(pi/params.POLES));
    end

    % region definition
    regions.Iron = [7:12, 16:20, 27:32, 36:40];
    regions.Air = [1:6, 13, 15, 21:26, 33, 35];
    regions.Magnet1down = 34;
    regions.Magnet1up = 14;
    
    % boundary definition
    boundaries.Dirichlet.patches = [19,20,39,40];
    boundaries.Dirichlet.sides = [2,2,2,2];
    boundaries.Coupling.patches = [1:6,21:26];
    boundaries.Coupling.sides = [3,3,3,3,3,3,3,3,3,3,3,3];
    % Magnetization
    magnetization = [pi/2-deg2rad(params.MA/2)+pi/params.POLES, -pi/2+deg2rad(params.MA/2)+pi/params.POLES];

    % Copy and rotate
    nsrf = numel(srf);
    IronInit = regions.Iron;
    AirInit = regions.Air;
    % MagnetsInit = regions.Magnets;
    boundariesInit = boundaries;
    magnetizationInit = magnetization;
    for I = 1:params.POLES/params.Symmetry-1
        for i = 1:nsrf
            srf(I*nsrf+i) = nrbtform(srf(i), vecrotz(I*2*pi/params.POLES));
        end
        regions.Iron = [regions.Iron, IronInit+nsrf*I];
        regions.Air = [regions.Air, AirInit+nsrf*I];
        regions.("Magnet"+num2str(I+1)+"down") = regions.Magnet1down + nsrf*I;
        regions.("Magnet"+num2str(I+1)+"up") = regions.Magnet1up + nsrf*I;
        % regions.Magnets = [regions.Magnets, MagnetsInit+ nsrf*I];
        boundaries.Dirichlet.patches = [boundaries.Dirichlet.patches, boundariesInit.Dirichlet.patches+nsrf*I];
        boundaries.Dirichlet.sides = [boundaries.Dirichlet.sides, boundariesInit.Dirichlet.sides];
        boundaries.Coupling.patches = [boundaries.Coupling.patches, boundariesInit.Coupling.patches+nsrf*I];
        boundaries.Coupling.sides = [boundaries.Coupling.sides, boundariesInit.Coupling.sides];
        magnetization = [magnetization, magnetizationInit+(pi+motorAngle)*I];
    end

    % Additional Boundaries if not full machine is simulated
    if params.Symmetry ~= 1
        nsrf = numel(srf);
        boundaries.Periodic1.patches = [38,37,32,26];
        boundaries.Periodic1.sides = [2,2,2,2];
        boundaries.Periodic2.patches = nsrf-[22,23,28,34];
        boundaries.Periodic2.sides = [2,2,2,2];
    end

    if (params.preview)
        preview_nurbs(srf, regions);
        % for i = 1:numel(point)
        %     scatter(point{i}(1), point{i}(2), "black", "filled");
        %     text(point{i}(1)+1e-4, point{i}(2), string(i))
        % end
        % view(2)
        % axis equal
    end
end

% crosspoint of x = p + lambda*v and circle ||x-c|| = r^2
function x = lineCircleCrosspoint(p, v, c, r)
    A = sum(v.^2);
    B = 2*sum((p-c).*v);
    C = sum((p-c).^2) - r^2;
    lambda = (-B + (B^2-4*A*C)^0.5)/(2*A);
    x = p + lambda*v;
end