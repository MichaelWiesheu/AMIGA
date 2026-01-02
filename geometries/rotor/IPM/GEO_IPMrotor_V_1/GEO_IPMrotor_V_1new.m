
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

    % hard coded (same discretization independent of parameters) / vs projected
%     a1 = motorAngle/9; 
%     a2 = 2*motorAngle/9;  
%     a3 = 3*motorAngle/9; 
%     a4 = beta-0.5*atan(params.RS/(params.RRO*2));
% %     a1 = atan2(point{19}(2), point{19}(1));
% %     a2 = atan2(point{20}(2), point{20}(1));
% %     a3 = atan2(point{21}(2), point{21}(1));
% %     a4 = atan2(point{22}(2), point{22}(1));
% 
%     % circs defining the refinement of the motor
%     circ1 = nrbcirc(params.RRO, [0, 0], 0, a1);
%     circ2 = nrbcirc(params.RRO, [0, 0], a1, a2);
%     circ3 = nrbcirc(params.RRO, [0, 0], a2, a3);
%     circ4 = nrbcirc(params.RRO, [0, 0], a3, a4);
%     circ5 = nrbcirc(params.RRO, [0, 0], a4, beta+beta-a4);
%     % refine circle as wanted...
%     circ1 = nrbrefine1D(circ1, params.REFINEMENT(1));
%     circ2 = nrbrefine1D(circ2, params.REFINEMENT(2));
%     circ3 = nrbrefine1D(circ3, params.REFINEMENT(3));
%     circ4 = nrbrefine1D(circ4, params.REFINEMENT(4));
%     circ5 = nrbrefine1D(circ5, params.REFINEMENT(5));
% 
%     % Hard coded values for air gap, which needs to remain the same
%     A1 = motorAngle/9; 
%     A2 = 2*motorAngle/9;
%     A3 = 3*motorAngle/9; 
%     A4 = 4*motorAngle/9;
%     srf(1) = nrbruled(circ1, nrbcirc(params.RAG, [0, 0], 0, A1));
% 
%     % air right slit
%     [RS_Top1, RS_1fix1, RS_Top2] = line2radius(nrbline(point{3}, point{7}), nrbline(point{7}, point{15}), params.RF);
%     [RS_1fix2, RS_2fix1, RS_Right1] = line2radius(nrbline(point{7}, point{15}), nrbline(point{15}, point{14}), params.RF);
%     [RS_2fix2, RS_3fix1, RS_Right3] = line2radius(nrbline(point{15}, point{14}), nrbline(point{14}, point{9}), params.RF);
%     [RS_3fix2, RS_Bot3, RS_Bot2] = line2radius(nrbline(point{14}, point{9}), nrbline(point{9}, point{5}), params.RF);
%     % If inner angle of right curves is > 90 deg, manually increase, such that
%     % geometry can be compared to ones with angles of < 90 deg
%     if numel(RS_Top2.knots) == 6
%         RS_Top2 = nrbkntins(RS_Top2, [0.5, 0.5]);
%     end
%     if numel(RS_Right1.knots) == 6
%         RS_Right1 = nrbkntins(RS_Right1, [0.5, 0.5]);
%     end
%     if numel(RS_Right3.knots) == 6
%         RS_Right3 = nrbkntins(RS_Right3, [0.5, 0.5]);
%     end
%     if numel(RS_Bot2.knots) == 6
%         RS_Bot2 = nrbkntins(RS_Bot2, [0.5, 0.5]);
%     end
% 
% %     RS_Right1 = nrbdegelev(RS_Right1, 1);
% %     RS_Right3 = nrbdegelev(RS_Right3, 1);
%     RS_Top3 = nrbline(RS_1fix1.coefs(1:2, 1), RS_1fix2.coefs(1:2, 2));
%     temp = nrbglue(nrbdegelev(RS_Top1, 1), RS_Top2, 2, 1);
%     RS_Top = nrbglue(temp, nrbdegelev(RS_Top3, 1), 2, 1);
%     RS_Top = nrbglue(RS_Top, RS_Right1, 2, 1);
%     RS_Top.knots = RS_Top.knots / max(RS_Top.knots);
% 
%     RS_Right = nrbline(RS_2fix1.coefs(1:2, 1), RS_2fix2.coefs(1:2, 2));
% 
%     RS_Bot1 = nrbline(RS_3fix1.coefs(1:2, 1), RS_3fix2.coefs(1:2, 2));
%     temp = nrbglue(RS_Right3, nrbdegelev(RS_Bot1, 1), 2, 1);
%     temp = nrbglue(temp, RS_Bot2, 2, 1);
%     RS_Bot = nrbglue(temp, nrbdegelev(RS_Bot3, 1), 2, 1);
%     RS_Bot.knots = RS_Bot.knots / max(RS_Bot.knots);
% 
%     % right iron
%     srf(2) = nrbruled(nrbreverse(RS_Right), circ1);
%     % air
%     srf(3) = nrbruled(nrbreverse(RS_Top), circ2);
%     % air slit right
%     srf(4) = nrbcoons(nrbreverse(RS_Bot), nrbreverse(nrbextract(srf(3), 3)), nrbline(point{5}, point{3}), nrbextract(srf(2), 3));
%     % air
%     srf(5) = nrbruled(nrbextract(srf(3), 4), nrbcirc(params.RAG, [0, 0], A1, A2));
%     srf(6) = nrbruled(circ3, nrbcirc(params.RAG, [0, 0], A2, A3));
%     % iron
%     srf(7) = nrbruled(circ3, nrbline(point{3}, point{2}));
% 
%     % Air slit left
%     [LS_Top1, LS_1fix1, LS_Top2] = line2radius(nrbline(point{2}, point{6}), nrbline(point{6}, point{12}), params.RF);
%     [LS_1fix2, LS_2fix1, LS_Left1] = line2radius(nrbline(point{6}, point{12}), nrbline(point{12}, point{13}), params.RF);
%     [LS_2fix2, LS_3fix1, LS_Left3] = line2radius(nrbline(point{12}, point{13}), nrbline(point{13}, point{8}), params.RF);
%     [LS_3fix2, LS_Bot3, LS_Bot2] = line2radius(nrbline(point{13}, point{8}), nrbline(point{8}, point{4}), params.RF);
%     if numel(LS_Top2.knots) == 6
%         LS_Top2 = nrbkntins(LS_Top2, [0.5, 0.5]);
%     end
%     if numel(LS_Left1.knots) == 6
%         LS_Left1 = nrbkntins(LS_Left1, [0.5, 0.5]);
%     end
%     if numel(LS_Left3.knots) == 6
%         LS_Left3 = nrbkntins(LS_Left3, [0.5, 0.5]);
%     end
%     if numel(LS_Bot2.knots) == 6
%         LS_Bot2 = nrbkntins(LS_Bot2, [0.5, 0.5]);
%     end
% 
%     LS_Top3 = nrbline(LS_1fix1.coefs(1:2, 1), LS_1fix2.coefs(1:2, 2));
%     temp = nrbglue(nrbdegelev(LS_Top1, 1), LS_Top2, 2, 1);
%     LS_Top = nrbglue(temp, nrbdegelev(LS_Top3, 1), 2, 1);
%     LS_Top = nrbglue(LS_Top, LS_Left1, 2, 1);
%     LS_Top.knots = LS_Top.knots / max(LS_Top.knots);
% 
%     LS_Left = nrbline(LS_2fix1.coefs(1:2, 1), LS_2fix2.coefs(1:2, 2));
% 
%     LS_Bot1 = nrbline(LS_3fix1.coefs(1:2, 1), LS_3fix2.coefs(1:2, 2));
%     temp = nrbglue(LS_Left3, nrbdegelev(LS_Bot1, 1), 2, 1);
%     temp = nrbglue(temp, LS_Bot2, 2, 1);
%     LS_Bot = nrbglue(temp, nrbdegelev(LS_Bot3, 1), 2, 1);
%     LS_Bot.knots = LS_Bot.knots / max(LS_Bot.knots);
%     % iron
%     srf(8) = nrbruled(circ4, LS_Top);
%     % magnet
%     srf(9) = nrbcoons(nrbline(point{4}, point{5}), nrbreverse(nrbextract(srf(7), 4)), nrbline(point{4}, point{2}), nrbextract(srf(4), 1));
%     % air slit left
%     srf(10) = nrbcoons(nrbreverse(LS_Bot), nrbextract(srf(8), 4), nrbextract(srf(9), 1), nrbreverse(LS_Left));
%     % air 
%     srf(11) = nrbruled(nrbextract(srf(8), 3), nrbcirc(params.RAG, [0, 0], A3, A4));
%     % iron
%     srf(12) = nrbruled(nrbextract(srf(9), 3), nrbline(point{16}, point{17}));
%     srf(13) = nrbruled(nrbextract(srf(4), 3), nrbline(point{17}, point{18}));
%     srf(14) = nrbruled(nrbcirc(params.RRI, [0, 0], 0, a4), nrbextract(srf(10), 3));
%     % in between patches
%     p1left = LS_Left.coefs(1:2, 1) + [-sin(beta); cos(beta)]*params.RS;
%     p2left = LS_Left.coefs(1:2, 2) + [-sin(beta); cos(beta)]*params.RS;
%     srf(15) = nrbruled(circ5, nrbline(LS_Left.coefs(1:2, 1), p1left));
%     srf(16) = nrbcoons(nrbextract(srf(10), 2), nrbline(p2left, p1left), nrbline(LS_Left.coefs(1:2, 2), p2left), nrbextract(srf(15), 4));
%     srf(17) = nrbruled(nrbextract(srf(16), 1), nrbcirc(params.RRI, [0, 0], a4, beta+(beta-a4)));
%     srf(18) = nrbruled(circ5, nrbcirc(params.RAG, [0, 0], A4, beta+(beta-A4)));
%     % mirror patches
%     nsrf = numel(srf);
%     mirror = diag(ones(4, 1));
%     mirror(2, 2) = -1;
%     for i = 1:14
%         srf(nsrf+i) = nrbtform(srf(i), mirror*vecrotz(-2*beta));
%     end
% 
%     % region definition
%     regions.Iron = [2, 3, 7, 8, 12:14, 15,16,17, 30:32, 20,21,25,26];
%     regions.Air = [1, 4, 5, 6, 10, 11, 18, 22, 28, 19, 23, 24, 29];
%     regions.Magnets = [9, 27];
%     regions.Magnet1down = 9;
%     regions.Magnet1up = 27;
% 
%     % boundary definition
%     boundaries.Dirichlet.patches = [14,17,32];
%     boundaries.Dirichlet.sides = [3,4,3];
%     boundaries.Coupling.patches = [1,5,6,11,18,29,24,23,19];
%     boundaries.Coupling.sides = [4,4,4,4,4,4,4,4,4];
% 
%     % magnetization
%     magnetization = [pi/2-deg2rad(params.MA/2)+pi/params.POLES, -pi/2+deg2rad(params.MA/2)+pi/params.POLES];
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
        figure
        hold on
        % preview_nurbs(srf, regions);
        for i = 1:numel(point)
            scatter(point{i}(1), point{i}(2), "black", "filled");
            text(point{i}(1)+1e-5, point{i}(2), string(i))
        end
        axis equal
    end

end

function [l1, l2, arc] = line2radius(line1, line2, radius)
    assert(size(line1.coefs, 2)==2, "Line1 needs to be a line");
    assert(size(line2.coefs, 2)==2, "Line2 needs to be a line");
    assert(all(line1.coefs(1:2, 2)==line2.coefs(1:2, 1)), "Endpoint of line1 needs to be starting point of line2");

    p1 = line1.coefs(1:2, 1);
    p2 = line1.coefs(1:2, 2);
    p3 = line2.coefs(1:2, 2);

    sp1 = vecnormalize(line1.coefs(1:2, end)-line1.coefs(1:2, 1));
    sp2 = vecnormalize(line2.coefs(1:2, end)-line2.coefs(1:2, 1));
    
    alpha = acos(sum(sp1.*sp2));
    % If angle is too small, replace radius by line
    if alpha < 1e-4
        warning("Small radius angle! Radius is removed!");
        frac = 0.001; % share of "arc" which is replaced by line
        l1 = nrbline(p1, frac*p1 + (1-frac)*p2);
        arc = nrbline(frac*p1 + (1-frac)*p2, frac*p3 + (1-frac)*p2);
        arc = nrbdegelev(arc, 1);
        l2 = nrbline(frac*p3 + (1-frac)*p2, p3);
        return
    end
    d = radius*tan(alpha/2);
    P1 = p2-d*sp1;
    l1 = nrbline(p1, P1);
    P2 = p2+d*sp2;
    l2 = nrbline(P2, p3);
    rvec = vecnormalize(0.5*(sp1-sp2));
    Pr = p2-(radius^2+d^2)^0.5*rvec;
    
    angle1 = atan2(P1(2)-Pr(2), P1(1)-Pr(1));
    angle2 = atan2(P2(2)-Pr(2), P2(1)-Pr(1));
    
    angle1 = angle1 + 2*pi*(angle1<0);
    angle2 = angle2 + 2*pi*(angle2<0);
    if angle1 > angle2
        angle1 = angle1 - 2*pi;
    end
    if angle2 > angle1 + pi
        temp = angle1;
        angle1 = angle2;
        angle2 = temp;
        arc = nrbreverse(nrbcirc(radius, Pr, angle1, angle2));
    else
        arc = nrbcirc(radius, Pr, angle1, angle2);
    end
end

function crv = nrbrefine1D (crv, nctrlptsins)
    vals = linspace(0, 1, nctrlptsins+2);
    vals(nctrlptsins+2) = [];
    vals(1) = [];
    crv = nrbkntins(crv, vals);
end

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

% % p1: startpoint, p2:endpoint, p3: center
% function [l1, l2, arc] = threePointRadius(p1, p2, p3, radius)
%     sp1 = vecnormalize(p3-p1);
%     sp2 = vecnormalize(p2-p3);
% 
%     alpha = acos(sum(sp1.*sp2));
%     % If angle is too small, replace radius by line
%     if alpha < 1e-4
%         warning("Small radius angle! Radius is removed!");
%         frac = 0.001; % share of "arc" which is replaced by line
%         l1 = nrbline(p1, frac*p1 + (1-frac)*p3);
%         arc = nrbline(frac*p1 + (1-frac)*p3, frac*p2 + (1-frac)*p3);
%         arc = nrbdegelev(arc, 1);
%         l2 = nrbline(frac*p2 + (1-frac)*p3, p2);
%         return
%     end
%     d = radius*tan(alpha/2);
%     P1 = p3-d*sp1;
%     l1 = nrbline(p1, P1);
%     P2 = p3+d*sp2;
%     l2 = nrbline(P2, p2);
%     rvec = vecnormalize(0.5*(sp1-sp2));
%     Pr = p3-(radius^2+d^2)^0.5*rvec;
% 
%     angle1 = atan2(P1(2)-Pr(2), P1(1)-Pr(1));
%     angle2 = atan2(P2(2)-Pr(2), P2(1)-Pr(1));
% 
%     angle1 = angle1 + 2*pi*(angle1<0);
%     angle2 = angle2 + 2*pi*(angle2<0);
%     if angle1 > angle2
%         angle1 = angle1 - 2*pi;
%     end
%     if angle2 > angle1 + pi
%         temp = angle1;
%         angle1 = angle2;
%         angle2 = temp;
%         arc = nrbreverse(nrbcirc(radius, Pr, angle1, angle2));
%     else
%         arc = nrbcirc(radius, Pr, angle1, angle2);
%     end
% end