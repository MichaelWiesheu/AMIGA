% GEO_IPMrotor_V_1: Interior Permanent Magnet geometry with V-type magnet positioning
%
%   [srf, regions, boundaries, params, magnetization] = GEO_IPMrotor_V_1(params);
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

function [srf, regions, boundaries, params, magnetization] = GEO_IPMrotor_V_1(params)
    arguments
        params.preview = true;
        params.POLES = 4;
        params.Symmetry = 4;
        params.REFINEMENT = [1, 0, 3, 0, 0];
    
        params.RRO = 50e-3;             % Rotor Radius Outer
        params.RRI = 14.55e-3;          % Rotor Radius Inner
        params.RAG = 50.5e-3;           % Radius Air Gap
    
        params.DMAG = 30e-3;            % Distance Magnet Positioning 
        params.LSLIT1 = 6.4e-3;         % Air Slit Positioning
        params.LSLIT2 = 4.3e-3;         % Air Slit Positioning
        params.DSLIT5 = 1.0e-3;         % Air Slit Positioning
        params.DSLIT6 = 2.0e-3;         % Air Slit Positioning
        params.MA = 150;                % Magnet opening Angle
        params.MH = 4.0e-3;             % Magnet Height
        params.MW = 22.0e-3;            % Magnet Width
        params.RA1 = 144.2;             % Air Slit Angle 1
        params.RA2 = 166.0;             % Air Slit Angle 2
        params.RF = 0.2e-3;             % Radius Fillets 
        params.RS = 1.0e-3;             % Rotor Iron Slit thickness
        params.RW2 = 1.0e-3;            % Air Slit Positioning
        params.RW3 = 1.0e-3;            % Air Slit Positioning
        params.RW4 = 1.0e-3;            % Air Slit Positioning
        params.RW5 = 1.0e-3;            % Air Slit Positioning
        params.WMAG = 4.0e-3;           % Width Magnet Positoning
        params.LumpMagnets (1,1) logical = false;
    end

    % calculated parameters
    beta = pi/params.POLES;
    motorAngle = 2*beta;
    magnetVec1 = [cosd(params.MA/2), -sind(params.MA/2)];
    magnetVec2 = [-sind(params.MA/2), -cosd(params.MA/2)];
    slitVec1 = [cosd(params.MA/2+params.RA1-180), -sind(params.MA/2+params.RA1-180)];
    slitVec2 = [cosd(params.MA/2+params.RA2-180), -sind(params.MA/2+params.RA2-180)];

    % point definitions
    point{1} = [1, 0]*params.RRI;
    % magnet
    point{2} = [params.DMAG, -params.WMAG];
    point{3} = point{2} + params.MW*magnetVec1;
    point{4} = point{2} + params.MH*magnetVec2;
    point{5} = point{4} + params.MW*magnetVec1;
    % rw points
    point{6} = point{2} - params.RW4*magnetVec1;
    point{7} = point{4} - params.RW5*magnetVec1;
    point{8} = point{3} + params.RW2*magnetVec1;
    point{9} = point{5} + params.RW3*magnetVec1;

    point{10} = [params.DMAG-params.DSLIT5, -params.RS/2];
    point{11} = [params.DMAG-params.DSLIT6, -params.RS/2];
    
    point{12} = point{8} + params.LSLIT2*slitVec2;
    point{13} = point{9} + params.LSLIT1*slitVec1;

    % fillets left
    [point{14}, point{15}, point{16}, point{17}] = threePointRadius(point{6}, point{11}, point{10}, params.RF);
    [point{18}, point{19}, point{20}, point{21}] = threePointRadius(point{7}, point{10}, point{11}, params.RF);
    [point{22}, point{23}, point{24}, point{25}] = threePointRadius(point{4}, point{11}, point{7}, params.RF);
    [point{26}, point{27}, point{28}, point{29}] = threePointRadius(point{2}, point{10}, point{6}, params.RF);
    
    % fillets right
    [point{30}, point{31}, point{32}, point{33}] = threePointRadius(point{8}, point{13}, point{12}, params.RF);
    [point{34}, point{35}, point{36}, point{37}] = threePointRadius(point{9}, point{12}, point{13}, params.RF);
    [point{38}, point{39}, point{40}, point{41}] = threePointRadius(point{3}, point{12}, point{8}, params.RF);
    [point{42}, point{43}, point{44}, point{45}] = threePointRadius(point{5}, point{13}, point{9}, params.RF);
   
    % inside points
    point{46} = 2/3*point{6} + 1/3*point{7};
    point{47} = 1/3*point{6} + 2/3*point{7};
    point{48} = 2/3*point{2} + 1/3*point{4};
    point{49} = 1/3*point{2} + 2/3*point{4};
    point{50} = 2/3*point{3} + 1/3*point{5};
    point{51} = 1/3*point{3} + 2/3*point{5};
    point{52} = 2/3*point{8} + 1/3*point{9};
    point{53} = 1/3*point{8} + 2/3*point{9};

    point{54} = [point{17}(1), 0];
    point{55} = [point{21}(1), 0];
    point{56} = params.RRI*[cos(beta), -sin(beta)];
    point{57} = params.RRO*[cos(beta), -sin(beta)];
    point{58} = vecnorm(point{5})*[cos(beta), -sin(beta)];
    point{59} = vecnormalize(point{11})*params.RRI;
    
    % Curves
    % hard coded (same discretization independent of parameters)
    a1 = motorAngle/9; 
    a2 = 2*motorAngle/9;  
    a3 = 3*motorAngle/9; 
    a4 = 4*motorAngle/9; 
    % a4 = beta-0.5*atan(params.RS/(params.RRO*2));
    % fix, only if not possible otherwise (for small RS), to not change NURBS weights
    % a4 = min(beta-0.5*atan(params.RS/(params.RRO*2)), beta-0.5*atan(0.9e-3/(params.RRO*2))); 

    % circs defining the refinement of the motor
    circ1 = nrbcirc(params.RRO, [0, 0], -beta, -beta+a1);
    circ2 = nrbcirc(params.RRO, [0, 0], -beta+a1, -beta+a2);
    circ3 = nrbcirc(params.RRO, [0, 0], -beta+a2, -beta+a3);
    circ4 = nrbcirc(params.RRO, [0, 0], -beta+a3, -beta+a4);
    circ5 = nrbcirc(params.RRO, [0, 0], -beta+a4, 0);
    % refine circle if needed...
    circ1 = nrbrefine1D(circ1, params.REFINEMENT(1));
    circ2 = nrbrefine1D(circ2, params.REFINEMENT(2));
    circ3 = nrbrefine1D(circ3, params.REFINEMENT(3));
    circ4 = nrbrefine1D(circ4, params.REFINEMENT(4));
    circ5 = nrbrefine1D(circ5, params.REFINEMENT(5));

    % nrbRight = threePointCircle(point{17}, point{15}, point{16});
    % nrbMid = nrbdegelev(nrbline(point{15}, point{19}), 1);
    % nrbLeft = threePointCircle(point{19}, point{21}, point{20});
    % InnerSlitTop = nrbglue(nrbglue(nrbRight, nrbMid, 2, 1), nrbLeft, 2, 1);
    % InnerSlitTop.knots = InnerSlitTop.knots/max(InnerSlitTop.knots);
    nrbLeft = nrbreverse(threePointCircle(point{19}, point{21}, point{20}));
    nrbMid = nrbdegelev(nrbline(point{19}, point{15}), 1);
    nrbRight = nrbreverse(threePointCircle(point{17}, point{15}, point{16}));
    InnerSlitTop = nrbglue(nrbglue(nrbLeft, nrbMid, 2, 1), nrbRight, 2, 1);
    InnerSlitTop.knots = InnerSlitTop.knots/max(InnerSlitTop.knots);

    nrbRight = nrbdegelev(nrbline(point{2}, point{26}), 1);
    if all(point{6} == point{29})
        nrbMid = nrbdegelev(nrbline(point{26}, point{27}));
    else
        nrbMid = threePointCircle(point{26}, point{27}, point{28});
    end
    nrbLeft = nrbdegelev(nrbline(point{27}, point{14}), 1);
    nrbLeft2 = threePointCircle(point{14}, point{17}, point{16});
    InnerSlitRight = nrbglue(nrbglue(nrbglue(nrbRight, nrbMid, 2,1), nrbLeft, 2,1), nrbLeft2, 2,1);
    InnerSlitRight.knots = InnerSlitRight.knots/max(InnerSlitRight.knots);

    nrbRight = nrbdegelev(nrbline(point{4}, point{22}), 1);
    if all(point{7} == point{22})
        nrbMid = nrbdegelev(nrbline(point{22}, point{23}));
    else
        nrbMid = nrbreverse(threePointCircle(point{23}, point{22}, point{24}));
    end
    nrbLeft = nrbdegelev(nrbline(point{23}, point{18}), 1);
    nrbLeft2 = nrbreverse(threePointCircle(point{21}, point{18}, point{20}));
    InnerSlitLeft = nrbglue(nrbglue(nrbglue(nrbRight, nrbMid, 2,1), nrbLeft, 2,1), nrbLeft2, 2,1);
    InnerSlitLeft.knots = InnerSlitLeft.knots/max(InnerSlitLeft.knots);

    InnerSlit1 = nrbglue(nrbline(point{48}, point{46}), nrbline(point{46}, point{16}), 2, 1);
    InnerSlit1.knots = InnerSlit1.knots/max(InnerSlit1.knots);
    InnerSlit2 = nrbglue(nrbline(point{49}, point{47}), nrbline(point{47}, point{20}), 2, 1);
    InnerSlit2.knots = InnerSlit2.knots/max(InnerSlit2.knots);

    nrbRight = threePointCircle(point{37}, point{35}, point{36});
    nrbMid = nrbdegelev(nrbline(point{35}, point{31}), 1);
    nrbLeft = threePointCircle(point{31}, point{33}, point{32});
    OuterSlitBot = nrbglue(nrbglue(nrbRight, nrbMid, 2, 1), nrbLeft, 2, 1);
    OuterSlitBot.knots = OuterSlitBot.knots/max(OuterSlitBot.knots);

    nrbRight2 = threePointCircle(point{33}, point{30}, point{32});
    nrbRight = nrbdegelev(nrbline(point{30}, point{39}), 1);
    if all(point{40} == point{41})
        nrbMid = nrbdegelev(nrbline(point{39}, point{38}), 1);
    else
        nrbMid = nrbreverse(threePointCircle(point{38}, point{39}, point{40}));
    end
    nrbLeft = nrbdegelev(nrbline(point{38}, point{3}), 1);
    
    OuterSlitRight = nrbglue(nrbglue(nrbglue(nrbRight2, nrbRight, 2,1), nrbMid, 2,1), nrbLeft, 2,1);
    OuterSlitRight.knots = OuterSlitRight.knots/max(OuterSlitRight.knots);

    nrbRight2 = nrbreverse(threePointCircle(point{34}, point{37}, point{36}));
    nrbRight = nrbdegelev(nrbline(point{34}, point{43}), 1);
    if all(point{44} == point{45})
        nrbMid = nrbdegelev(nrbline(point{43}, point{42}), 1);
    else
        nrbMid = nrbreverse(threePointCircle(point{42}, point{43}, point{44}));
    end
    nrbLeft = nrbdegelev(nrbline(point{42}, point{5}), 1);
    
    OuterSlitLeft = nrbglue(nrbglue(nrbglue(nrbRight2, nrbRight, 2,1), nrbMid, 2,1), nrbLeft, 2,1);
    OuterSlitLeft.knots = OuterSlitLeft.knots/max(OuterSlitLeft.knots);

    OuterSlit1 = nrbglue(nrbline(point{32}, point{52}), nrbline(point{52}, point{50}), 2, 1);
    OuterSlit1.knots = OuterSlit1.knots/max(OuterSlit1.knots);
    OuterSlit2 = nrbglue(nrbline(point{36}, point{53}), nrbline(point{53}, point{51}), 2, 1);
    OuterSlit2.knots = OuterSlit2.knots/max(OuterSlit2.knots);

    % surfaces
    % outer iron parts
    srf(1) = nrbruled(OuterSlitBot, circ1);
    srf(2) = nrbruled(OuterSlitRight, circ2);
    srf(3) = nrbruled(nrbline(point{3}, point{2}), circ3);
    srf(4) = nrbruled(InnerSlitRight, circ4);
    srf(5) = nrbruled(nrbline(point{17}, point{54}), circ5);

    % keyboard
    % outer air slit
    srf(6) = nrbruled(nrbextract(srf(1), 3), nrbline(point{36}, point{32}));
    
    u1 = nrbline(point{32}, point{33});
    u2 = nrbline(point{50}, point{3});
    v1 = OuterSlit1;
    v2 = nrbextract(srf(2), 3);
    srf(7) = nrbcoons(u1,u2,v1,v2);

    u1 = nrbextract(srf(6), 4);
    u2 = nrbline(point{51}, point{50});
    v1 = OuterSlit2;
    v2 = nrbextract(srf(7), 1);
    srf(8) = nrbcoons(u1,u2,v1,v2);

    u1 = nrbline(point{37}, point{36});
    u2 = nrbline(point{5}, point{51});
    v1 = OuterSlitLeft;
    v2 = nrbextract(srf(8), 1);
    srf(9) = nrbcoons(u1,u2,v1,v2);

    % magnet
    srf(10) = nrbruled(nrbextract(srf(3), 3), nrbline(point{50}, point{48}));
    u1 = nrbextract(srf(8), 4);
    u2 = nrbline(point{49}, point{48});
    v1 = nrbline(point{51}, point{49});
    v2 = nrbextract(srf(10), 4);
    srf(11) = nrbcoons(u1,u2,v1,v2);
    srf(12) = nrbruled(nrbextract(srf(11), 1), nrbline(point{5}, point{4}));

    % inner air slit
    srf(13) = nrbruled(nrbextract(srf(4), 3), InnerSlit1);
    
    u1 = nrbextract(srf(11), 4);
    u2 = nrbline(point{20}, point{16});
    v1 = InnerSlit2;
    v2 = nrbextract(srf(13), 4);
    srf(14) = nrbcoons(u1,u2,v1,v2);

    srf(15) = nrbruled(InnerSlitLeft, nrbextract(srf(14), 1));
    srf(16) = nrbruled(nrbextract(srf(14), 4), InnerSlitTop);

    % lower iron parts
    srf(17) = nrbruled(nrbline(point{57}, point{58}), nrbextract(srf(9), 1));
    srf(18) = nrbruled(nrbline(point{58}, point{56}), nrbextract(srf(12), 4));
    srf(19) = nrbruled(threePointCircle(point{56}, point{59}, [0,0]), nrbextract(srf(15), 3));

    nrbRight = nrbextract(srf(5), 3);
    nrbBot = nrbextract(srf(16), 4);
    nrbTop = nrbline(point{55}, point{54});
    nrbLeft = nrbline(point{21}, point{55});
    srf(20) = nrbcoons(nrbBot, nrbTop, nrbLeft, nrbRight);
    srf(21) = nrbruled(threePointCircle(point{59}, point{1}, [0,0]), nrbextract(srf(20), 1));
    % 
    % % air gap patches
    srf(22) = nrbruled(nrbextract(srf(1), 4), nrbcirc(params.RAG, [0,0], -beta, -beta+a1));
    srf(23) = nrbruled(nrbextract(srf(2), 4), nrbcirc(params.RAG, [0,0], -beta+a1, -beta+a2));
    srf(24) = nrbruled(nrbextract(srf(3), 4), nrbcirc(params.RAG, [0,0], -beta+a2, -beta+a3));
    srf(25) = nrbruled(nrbextract(srf(4), 4), nrbcirc(params.RAG, [0,0], -beta+a3, -beta+a4));
    srf(26) = nrbruled(nrbextract(srf(5), 4), nrbcirc(params.RAG, [0,0], -beta+a4, 0));

    % regions.Iron = [1:5, 17:21];
    % regions.Air = [6:9, 13:16, 22:26];
    % regions.Magnet1down = 10:12;
    % mirror patches
    nsrf = numel(srf);
    mirror = diag(ones(4, 1));
    mirror(2, 2) = -1;
    for iSrf = 1:nsrf
        srf(nsrf+iSrf) = nrbtform(srf(iSrf), mirror);
    end
    regions.Iron = [1:5, 17:21, 27:31, 43:47];
    regions.Air = [6:9, 13:16, 22:26, 32:35, 39:42, 48:52];
    regions.Magnets = [10:12, 36:38];
    regions.Magnet1down = 10:12;
    regions.Magnet1up = 36:38;
    % rotate
    nsrf = numel(srf);
    for iSrf = 1:nsrf
        srf(iSrf) = nrbtform(srf(iSrf), vecrotz(beta));
    end

%     % boundary definition
    boundaries.Dirichlet.patches = [19,21,45,47];
    boundaries.Dirichlet.sides = [3,3,3,3];
    boundaries.Coupling.patches = [22,23,24,25,26,48,49,50,51,52];
    boundaries.Coupling.sides = [4,4,4,4,4,4,4,4,4,4];

    % magnetization
    magnetization = [pi/2-deg2rad(params.MA/2)+pi/params.POLES, -pi/2+deg2rad(params.MA/2)+pi/params.POLES];

    % copy and rotate
    nsrf = numel(srf);
    regionsInit = regions;
    boundariesInit = boundaries;
    magnetizationInit = magnetization;
    for I = 1:params.POLES/params.Symmetry-1
        for i = 1:nsrf
            srf(I*nsrf+i) = nrbtform(srf(i), vecrotz(I*2*pi/params.POLES));
        end
        regions.Iron = [regions.Iron, regionsInit.Iron+nsrf*I];
        regions.Air = [regions.Air, regionsInit.Air+nsrf*I];
        regions.("Magnet"+num2str(I+1)+"down") = regionsInit.Magnet1down + nsrf*I;
        regions.("Magnet"+num2str(I+1)+"up") = regionsInit.Magnet1up + nsrf*I;
        regions.Magnets = [regions.Magnets, regionsInit.Magnets+ nsrf*I];
        boundaries.Dirichlet.patches = [boundaries.Dirichlet.patches, boundariesInit.Dirichlet.patches+nsrf*I];
        boundaries.Dirichlet.sides = [boundaries.Dirichlet.sides, boundariesInit.Dirichlet.sides];
        boundaries.Coupling.patches = [boundaries.Coupling.patches, boundariesInit.Coupling.patches+nsrf*I];
        boundaries.Coupling.sides = [boundaries.Coupling.sides, boundariesInit.Coupling.sides];
        magnetization = [magnetization, magnetizationInit+(pi+motorAngle)*I];
    end

    if params.LumpMagnets
        regionsNoMagnets.Iron = regions.Iron;
        regionsNoMagnets.Air = regions.Air;
        regionsNoMagnets.Magnets = regions.Magnets;
        regions = regionsNoMagnets;
    else
        regions = rmfield(regions, "Magnets");
    end

    % Additional Boundaries if not full machine is simulated
    nsrf = numel(srf);
    if params.Symmetry ~= 1
        boundaries.Periodic1.patches = [17,18,22];
        boundaries.Periodic1.sides = [3,3,1];
        boundaries.Periodic2.patches = nsrf-[9,8,4];
        boundaries.Periodic2.sides = [3,3,1];
    end

    if (params.preview)
        preview_nurbs(srf, regions);
        % for iSrf = 1:numel(point)
        %     scatter(point{iSrf}(1), point{iSrf}(2), "black", "filled");
        %     text(point{iSrf}(1)+1e-5, point{iSrf}(2), string(iSrf))
        % end
        % axis equal
    end

end

% function crv = nrbrefine1D (crv, nctrlptsins)
%     vals = linspace(0, 1, nctrlptsins+2);
%     vals(nctrlptsins+2) = [];
%     vals(1) = [];
%     crv = nrbkntins(crv, vals);
% end

% p1: startpoint, p2:endpoint, p3: center
function circ = threePointCircle(p1, p2, p3)
    assert(abs(vecnorm(p1-p3) - vecnorm(p2-p3)) < 1e-10);
    
    R = vecnorm(p3-p1);
    angle1 = atan2(p1(2)-p3(2), p1(1)-p3(1));
    angle2 = atan2(p2(2)-p3(2), p2(1)-p3(1));
    % circ = nrbcirc(R, p3, angle1, angle2);
    
    angle1 = angle1 + 2*pi*(angle1<0);
    angle2 = angle2 + 2*pi*(angle2<0);
    if angle1 > angle2
        angle1 = angle1 - 2*pi;
    end
    if angle2 > angle1 + pi
        temp = angle1;
        angle1 = angle2;
        angle2 = temp;
        circ = nrbreverse(nrbcirc(R, p3, angle1, angle2));
    else
        circ = nrbcirc(R, p3, angle1, angle2);
    end
end

% p1: startpoint, p2:endpoint, p3: center
function [pLeft, pRight, pCenter, pMid] = threePointRadius(p1, p2, p3, radius)
    v1 = vecnormalize(p3-p1);
    v2 = vecnormalize(p2-p3);
    
    alpha = acos(sum(v1.*v2)); % inside angle of vectors
    % If angle is too small, replace radius by line
    if alpha < 1e-4
        warning("Small radius angle! Radius is removed!");
        frac = 0.001; % share of "arc" which is replaced by line
        pLeft = frac*p1 + (1-frac)*p3;
        pRight = frac*p2 + (1-frac)*p3;
        pCenter = (pLeft+pRight)/2;
        pMid = (pLeft+pRight)/2;
        return
    end
    % d = radius*tan(alpha/2);
    d = radius/tan((pi-alpha)/2);
    pLeft = p3-d*v1;
    pRight = p3+d*v2;

    vR = vecnormalize(0.5*(v2-v1));
    pCenter = p3+(radius^2+d^2)^0.5*vR;
    pMid = pCenter - vR*radius;
end
