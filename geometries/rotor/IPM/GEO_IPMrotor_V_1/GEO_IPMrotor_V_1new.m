
function [srf, regions, boundaries, params, magnetization] = GEO_IPMrotor_V_1new (params)
    arguments
        params.preview = true;
        params.POLES = 4;
        params.Symmetry = 4;
        params.REFINEMENT = [1, 0, 3, 0, 1];
    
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
    gamma = atan(params.WMAG/params.DMAG);
    delta = beta-gamma;
    epsilon = deg2rad(params.MA/2)-beta;
    phi1 = deg2rad(rad2deg(epsilon) + params.RA1 - 180);
    phi2 = deg2rad(rad2deg(epsilon) + params.RA2 - 180);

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


    % inner air slit
    nrbRight = threePointCircle(point{17}, point{15}, point{16});
    nrbMid = nrbdegelev(nrbline(point{15}, point{19}), 1);
    nrbLeft = threePointCircle(point{19}, point{21}, point{20});
    nrb1 = nrbglue(nrbglue(nrbRight, nrbMid, 2, 1), nrbLeft, 2, 1);
    nrb1.knots = nrb1.knots/max(nrb1.knots);
    nrb2 = nrbline(point{16}, point{20});
    srf(1) = nrbruled(nrb1, nrb2);

    nrbRight = nrbdegelev(nrbline(point{2}, point{26}), 1);
    if all(point{6} == point{29})
        nrbMid = nrbdegelev(nrbline(point{26}, point{27}));
    else
        nrbMid = threePointCircle(point{26}, point{27}, point{28});
    end
    nrbLeft = nrbdegelev(nrbline(point{27}, point{14}), 1);
    nrbLeft2 = threePointCircle(point{14}, point{17}, point{16});
    nrb1 = nrbglue(nrbglue(nrbglue(nrbRight, nrbMid, 2,1), nrbLeft, 2,1), nrbLeft2, 2,1);
    nrb1.knots = nrb1.knots/max(nrb1.knots);

    nrb2 = nrbglue(nrbline(point{48}, point{46}), nrbline(point{46}, point{16}), 2, 1);
    nrb2.knots = nrb2.knots/max(nrb2.knots);
    srf(2) = nrbruled(nrb1, nrb2);

    nrbRight = nrbdegelev(nrbline(point{4}, point{22}), 1);
    if all(point{7} == point{22})
        nrbMid = nrbdegelev(nrbline(point{22}, point{23}));
    else
        nrbMid = nrbreverse(threePointCircle(point{23}, point{22}, point{24}));
    end
    nrbLeft = nrbdegelev(nrbline(point{23}, point{18}), 1);
    nrbLeft2 = nrbreverse(threePointCircle(point{21}, point{18}, point{20}));
    nrb1 = nrbglue(nrbglue(nrbglue(nrbRight, nrbMid, 2,1), nrbLeft, 2,1), nrbLeft2, 2,1);
    nrb1.knots = nrb1.knots/max(nrb1.knots);

    nrb2 = nrbglue(nrbline(point{49}, point{47}), nrbline(point{47}, point{20}), 2, 1);
    nrb2.knots = nrb2.knots/max(nrb2.knots);
    srf(3) = nrbruled(nrb1, nrb2);

    nrbTop = nrbreverse(nrbextract(srf(1), 4));
    nrbRight = nrbextract(srf(2), 4);
    nrbLeft = nrbextract(srf(3), 4);
    nrbBot = nrbline(point{49}, point{48});
    srf(4) = nrbcoons(nrbBot, nrbTop, nrbLeft, nrbRight);


     % outer air slit
    nrbRight = threePointCircle(point{37}, point{35}, point{36});
    nrbMid = nrbdegelev(nrbline(point{35}, point{31}), 1);
    nrbLeft = threePointCircle(point{31}, point{33}, point{32});
    nrb1 = nrbglue(nrbglue(nrbRight, nrbMid, 2, 1), nrbLeft, 2, 1);
    nrb1.knots = nrb1.knots/max(nrb1.knots);
    nrb2 = nrbline(point{36}, point{32});
    srf(5) = nrbruled(nrb1, nrb2);

    nrbRight2 = threePointCircle(point{33}, point{30}, point{32});
    nrbRight = nrbdegelev(nrbline(point{30}, point{39}), 1);
    if all(point{8} == point{41})
        nrbMid = nrbdegelev(nrbline(point{39}, point{38}));
    else
        nrbMid = nrbreverse(threePointCircle(point{38}, point{39}, point{40}));
    end
    nrbLeft = nrbdegelev(nrbline(point{38}, point{3}), 1);
    
    nrb1 = nrbglue(nrbglue(nrbglue(nrbRight2, nrbRight, 2,1), nrbMid, 2,1), nrbLeft, 2,1);
    nrb1.knots = nrb1.knots/max(nrb1.knots);

    nrb2 = nrbglue(nrbline(point{32}, point{52}), nrbline(point{52}, point{50}), 2, 1);
    nrb2.knots = nrb2.knots/max(nrb2.knots);
    srf(6) = nrbruled(nrb1, nrb2);

    nrbRight2 = nrbreverse(threePointCircle(point{34}, point{37}, point{36}));
    nrbRight = nrbdegelev(nrbline(point{34}, point{43}), 1);
    if all(point{8} == point{41})
        nrbMid = nrbdegelev(nrbline(point{43}, point{42}));
    else
        nrbMid = nrbreverse(threePointCircle(point{42}, point{43}, point{44}));
    end
    nrbLeft = nrbdegelev(nrbline(point{42}, point{5}), 1);
    
    nrb1 = nrbglue(nrbglue(nrbglue(nrbRight2, nrbRight, 2,1), nrbMid, 2,1), nrbLeft, 2,1);
    nrb1.knots = nrb1.knots/max(nrb1.knots);

    nrb2 = nrbglue(nrbline(point{36}, point{53}), nrbline(point{53}, point{51}), 2, 1);
    nrb2.knots = nrb2.knots/max(nrb2.knots);
    srf(7) = nrbruled(nrb1, nrb2);

    nrbTop = nrbline(point{51}, point{50});
    nrbRight = nrbextract(srf(6), 4);
    nrbLeft = nrbextract(srf(7), 4);
    nrbBot = nrbextract(srf(5), 4);
    srf(8) = nrbcoons(nrbBot, nrbTop, nrbLeft, nrbRight);

    % hard coded (same discretization independent of parameters) / vs projected
    a1 = motorAngle/9; 
    a2 = 2*motorAngle/9;  
    a3 = 3*motorAngle/9; 
    a4 = beta-0.5*atan(params.RS/(params.RRO*2));

    % circs defining the refinement of the motor
    circ1 = nrbcirc(params.RRO, [0, 0], -beta, -beta+a1);
    circ2 = nrbcirc(params.RRO, [0, 0], -beta+a1, -beta+a2);
    circ3 = nrbcirc(params.RRO, [0, 0], -beta+a2, -beta+a3);
    circ4 = nrbcirc(params.RRO, [0, 0], -beta+a3, -beta+a4);
    circ5 = nrbcirc(params.RRO, [0, 0], -beta+a4, 0);
    % refine circle as wanted...
    circ1 = nrbrefine1D(circ1, params.REFINEMENT(1));
    circ2 = nrbrefine1D(circ2, params.REFINEMENT(2));
    circ3 = nrbrefine1D(circ3, params.REFINEMENT(3));
    circ4 = nrbrefine1D(circ4, params.REFINEMENT(4));
    circ5 = nrbrefine1D(circ5, params.REFINEMENT(5));

    % upper iron parts
    srf(9) = nrbruled(nrbextract(srf(5), 3), circ1);
    srf(10) = nrbruled(nrbextract(srf(6), 3), circ2);
    srf(11) = nrbruled(nrbline(point{3}, point{2}), circ3);
    srf(12) = nrbruled(nrbextract(srf(2), 3), circ4);
    srf(13) = nrbruled(nrbline(point{17}, point{54}), circ5);

    % magnet patches
    srf(14) = nrbruled(nrbextract(srf(11), 3), nrbline(point{50}, point{48}));
    srf(15) = nrbruled(nrbextract(srf(14), 4), nrbline(point{51}, point{49}));
    srf(16) = nrbruled(nrbextract(srf(15), 4), nrbline(point{5}, point{4}));

    % lower iron parts
    srf(17) = nrbruled(nrbline(point{57}, point{58}), nrbextract(srf(7), 3));
    srf(18) = nrbruled(nrbline(point{58}, point{56}), nrbextract(srf(16), 4));
    srf(19) = nrbruled(threePointCircle(point{56}, point{59}, [0,0]), nrbextract(srf(3), 3));
    
    nrbRight = nrbextract(srf(13), 3);
    nrbBot = nrbreverse(nrbextract(srf(1), 3));
    nrbTop = nrbline(point{55}, point{54});
    nrbLeft = nrbline(point{21}, point{55});
    srf(20) = nrbcoons(nrbBot, nrbTop, nrbLeft, nrbRight);
    srf(21) = nrbruled(threePointCircle(point{59}, point{1}, [0,0]), nrbextract(srf(20), 1));

    % air gap patches
    srf(22) = nrbruled(nrbextract(srf(9), 4), nrbcirc(params.RAG, [0,0], -beta, -beta+a1));
    srf(23) = nrbruled(nrbextract(srf(10), 4), nrbcirc(params.RAG, [0,0], -beta+a1, -beta+a2));
    srf(24) = nrbruled(nrbextract(srf(11), 4), nrbcirc(params.RAG, [0,0], -beta+a2, -beta+a3));
    srf(25) = nrbruled(nrbextract(srf(12), 4), nrbcirc(params.RAG, [0,0], -beta+a3, -beta+a4));
    srf(26) = nrbruled(nrbextract(srf(13), 4), nrbcirc(params.RAG, [0,0], -beta+a4, 0));

    % mirror patches
    nsrf = numel(srf);
    mirror = diag(ones(4, 1));
    mirror(2, 2) = -1;
    for iSrf = 1:nsrf
        srf(nsrf+iSrf) = nrbtform(srf(iSrf), mirror);
    end
    % rotate
    nsrf = numel(srf);
    for iSrf = 1:nsrf
        srf(iSrf) = nrbtform(srf(iSrf), vecrotz(beta));
    end

    regions.Air = [1:8, 22:26, 27:34, 48:52];
    regions.Iron = [9:13, 17:21, 35:39, 43:47];
    regions.Magnet1down = 14:16;
    regions.Magnet1up = 40:42;
 
%     % boundary definition
    boundaries.Dirichlet.patches = [14,17,32];
    boundaries.Dirichlet.sides = [3,4,3];
    boundaries.Coupling.patches = [1,5,6,11,18,29,24,23,19];
    boundaries.Coupling.sides = [4,4,4,4,4,4,4,4,4];
% 
%     % magnetization
    magnetization = [pi/2-deg2rad(params.MA/2)+pi/params.POLES, -pi/2+deg2rad(params.MA/2)+pi/params.POLES];
% 
%     % copy and rotate
%     nsrf = numel(srf);
%     regionsInit = regions;
%     boundariesInit = boundaries;
%     magnetizationInit = magnetization;
%     for I = 1:params.POLES/params.Symmetry-1
%         for i = 1:nsrf
%             srf(I*nsrf+i) = nrbtform(srf(i), vecrotz(I*2*pi/params.POLES));
%         end
%         regions.Iron = [regions.Iron, regionsInit.Iron+nsrf*I];
%         regions.Air = [regions.Air, regionsInit.Air+nsrf*I];
%         regions.("Magnet"+num2str(I+1)+"down") = regionsInit.Magnet1down + nsrf*I;
%         regions.("Magnet"+num2str(I+1)+"up") = regionsInit.Magnet1up + nsrf*I;
%         regions.Magnets = [regions.Magnets, regionsInit.Magnets+ nsrf*I];
%         boundaries.Dirichlet.patches = [boundaries.Dirichlet.patches, boundariesInit.Dirichlet.patches+nsrf*I];
%         boundaries.Dirichlet.sides = [boundaries.Dirichlet.sides, boundariesInit.Dirichlet.sides];
%         boundaries.Coupling.patches = [boundaries.Coupling.patches, boundariesInit.Coupling.patches+nsrf*I];
%         boundaries.Coupling.sides = [boundaries.Coupling.sides, boundariesInit.Coupling.sides];
%         magnetization = [magnetization, magnetizationInit+(pi+motorAngle)*I];
%     end
% 
%     if params.LumpMagnets
%         regionsNoMagnets.Iron = regions.Iron;
%         regionsNoMagnets.Air = regions.Air;
%         regionsNoMagnets.Magnets = regions.Magnets;
%         regions = regionsNoMagnets;
%     else
%         regions = rmfield(regions, "Magnets");
%     end
% 
%     % Additional Boundaries if not full machine is simulated
%     if params.Symmetry == 1
%         % do nothing
%     else
%         nsrf = numel(srf);
%         boundaries.Periodic1.patches = [12,13,1];
%         boundaries.Periodic1.sides = [4,4,1];
%         boundaries.Periodic2.patches = nsrf-[2,1,13];
%         boundaries.Periodic2.sides = [4,4,1];
%     end

    if (params.preview)
        % figure
        % hold on
        preview_nurbs(srf, regions);
        for iSrf = 1:numel(point)
            scatter(point{iSrf}(1), point{iSrf}(2), "black", "filled");
            text(point{iSrf}(1)+1e-5, point{iSrf}(2), string(iSrf))
        end
        axis equal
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
    angle1 = atan2(p1(2)-p3(2), p1(1)-p3(1));
    angle2 = atan2(p2(2)-p3(2), p2(1)-p3(1));
    R = vecnorm(p3-p1);

    assert(abs(vecnorm(p1-p3) - vecnorm(p2-p3)) < 1e-10);
    circ = nrbcirc(R, p3, angle1, angle2);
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
