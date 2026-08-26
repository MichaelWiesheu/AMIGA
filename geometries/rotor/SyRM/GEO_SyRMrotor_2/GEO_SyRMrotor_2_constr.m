
function c = GEO_SyRMrotor_2_constr(params)
    arguments
        params.preview (1, 1) logical = true;
        params.POLES = 4;
        params.Symmetry = 4;
        params.FixAG (1,1) logical = true;          % same AG mapping independent of parameters
        
        params.RAG = 50.5e-3;                       % Radius Air Gap
        params.RRI = 25e-3;                         % Rotor Radius Inner
        params.RRO = 50e-3;                         % Rotor Radius Outer
        params.BN {mustBeGreaterThan(params.BN, 0), mustBeInteger} = 3;     % Barrier Number
        params.AngleBarrier (1,:) double = [];   % Barrier Angles (array with values for each barrier)
        params.AngleCarrier (1,:) double = [];   % Carrier Angles (array with values for each carrier)
        params.CW (1,:) double = [];             % Carrier Width at center (array with values for each barrier)
        params.BW (1,:) double = [];             % Barrier Width at center (array with values for each carrier)
        params.WOB (1,:) double = [];            % Width Outer Bridge (array with values for each carrier)
        params.R1 (1,:) double = [];             % Radius 1 (array with values for each carrier)
        params.R2 (1,:) double = [];             % Radius 2 (array with values for each carrier)
    end

    if isscalar(params.AngleBarrier)
        params.AngleBarrier = repmat(params.AngleBarrier, [1, params.BN]);
    end
    if isscalar(params.AngleCarrier)
        params.AngleCarrier = repmat(params.AngleCarrier, [1, params.BN]);
    end
    if isscalar(params.CW)
        params.CW = repmat(params.CW, [1, params.BN]);
    end
    if isscalar(params.BW)
        params.BW = repmat(params.BW, [1, params.BN]);
    end
    if isscalar(params.WOB)
        params.WOB = repmat(params.WOB, [1, params.BN]);
    end
    if isscalar(params.R1)
        params.R1 = repmat(params.R1, [1, params.BN]);
    end
    if isscalar(params.R2)
        params.R2 = repmat(params.R2, [1, params.BN]);
    end

    % calculated parameters
    beta = pi/params.POLES;
    % if barrier number is different from standard and not set: adjust standard parameters
    if numel(params.AngleBarrier) ~= params.BN
        params.AngleBarrier = ones(1, params.BN)*beta/(params.BN+1)/2.3;
    end
    if numel(params.AngleCarrier) ~= params.BN
        params.AngleCarrier = ones(1, params.BN)*beta/(params.BN+1)/2.3;
    end
    if numel(params.WOB) ~= params.BN
        params.WOB = ones(1, params.BN)*5e-4;
    end
    if numel(params.CW) ~= params.BN
        params.CW = ones(1, params.BN)*(params.RRO-params.RRI-params.WOB(end))/(params.BN+0.5)/2;
    end
    if numel(params.BW) ~= params.BN
        params.BW = ones(1, params.BN)*(params.RRO-params.RRI-params.WOB(end))/(params.BN+0.5)/2;
    end
    if numel(params.R1) ~= params.BN
        params.R1 = ones(1, params.BN)*1e-3/params.BN;
    end
    if numel(params.R2) ~= params.BN
        params.R2 = ones(1, params.BN)*1e-3/params.BN;
    end


    point = cell(10, params.BN);
    % point definition
    for iBarrier = 1:params.BN
        % circle 1
        point{1, iBarrier} = [params.RRI + sum(params.CW(1:iBarrier)) + sum(params.BW(1:(iBarrier-1))), 0];
        angle = beta - sum(params.AngleBarrier(1:iBarrier)) - sum(params.AngleCarrier(1:(iBarrier-1)));
        point{2, iBarrier} = [cos(angle), sin(angle)]*(params.RRO-params.WOB(iBarrier));
        
        alpha = atan2(point{2, iBarrier}(2), point{2, iBarrier}(1)-point{1, iBarrier}(1));
        L = vecnorm(point{2, iBarrier}-point{1, iBarrier});
        R1 = L/(2*cos(alpha));
        point{3, iBarrier} = point{1, iBarrier} + [R1, 0];    % center circle 1

        % edge fillet 1
        d1 = vecnorm(point{3, iBarrier});
        rho1 = params.RRO - params.WOB(iBarrier) - params.R1(iBarrier);
        rho2 = R1 - params.R1(iBarrier);
        a = (rho1^2 - rho2^2 + d1 ^2)/(2*d1);
        h = (rho1^2- a^2)^0.5;
        u = point{3, iBarrier} / vecnorm(point{3, iBarrier});
        n = [-u(2), u(1)];
        
        point{4, iBarrier} = a*u + h*n;

        point{5, iBarrier} = point{4, iBarrier}/vecnorm(point{4, iBarrier}) * (params.RRO - params.WOB(iBarrier));
        point{6, iBarrier} = point{3, iBarrier} + (point{4, iBarrier}-point{3, iBarrier})/vecnorm(point{4, iBarrier}-point{3, iBarrier}) * R1;
        n = (point{6, iBarrier}-point{4, iBarrier}) + (point{5, iBarrier}-point{4, iBarrier});
        n = n/vecnorm(n);
        point{7, iBarrier} = point{4, iBarrier} + params.R1(iBarrier)*n;

        point{8, iBarrier} = point{1, iBarrier} + [1/4*params.BW(iBarrier), 0];

        a1 = atan2(point{6, iBarrier}(2)-point{3, iBarrier}(2), point{6, iBarrier}(1)-point{3, iBarrier}(1));
        point{9, iBarrier} = point{3, iBarrier} + [cos((a1+pi)/2), sin((a1+pi)/2)] * vecnorm(point{6, iBarrier} - point{3, iBarrier});

        point{10, iBarrier} = point{2, iBarrier}/vecnorm(point{2, iBarrier})*params.RRO;
        if params.FixAG
            % always same discretization
            gamma = beta - beta/(2*params.BN+3) - beta/(2*params.BN+3)*(iBarrier-1)*2;
            % point{10, iBarrier} = [cos(gamma), sin(gamma)]*params.RRO;
            point{11, iBarrier} = [cos(gamma), sin(gamma)]*params.RAG;
        else
            % projection depending on barrier position
            point{11, iBarrier} = point{2, iBarrier}/vecnorm(point{2, iBarrier})*params.RAG;
        end
        
        % circle 2 %%%%%%%%%%%%%%%%%%%%
        point{21, iBarrier} = [params.RRI + sum(params.CW(1:iBarrier)) + sum(params.BW(1:iBarrier)), 0];
        angle = beta - sum(params.AngleBarrier(1:iBarrier)) - sum(params.AngleCarrier(1:iBarrier));
        point{22, iBarrier} = [cos(angle), sin(angle)]*(params.RRO-params.WOB(iBarrier));
        
        alpha = atan2(point{22, iBarrier}(2), point{22, iBarrier}(1)-point{21, iBarrier}(1));
        L = vecnorm(point{22, iBarrier}-point{21, iBarrier});
        R1 = L/(2*cos(alpha));
        point{23, iBarrier} = point{21, iBarrier} + [R1, 0];    % center circle 1

        % edge fillet 2
        d1 = vecnorm(point{23, iBarrier});
        rho1 = params.RRO - params.WOB(iBarrier) - params.R2(iBarrier);
        rho2 = R1 + params.R2(iBarrier);
        a = (rho1^2 - rho2^2 + d1 ^2)/(2*d1);
        h = (rho1^2- a^2)^0.5;
        u = point{23, iBarrier} / vecnorm(point{23, iBarrier});
        n = [-u(2), u(1)];
        
        point{24, iBarrier} = a*u + h*n;

        point{25, iBarrier} = point{24, iBarrier}/vecnorm(point{24, iBarrier}) * (params.RRO - params.WOB(iBarrier));
        point{26, iBarrier} = point{23, iBarrier} + (point{24, iBarrier}-point{23, iBarrier})/vecnorm(point{24, iBarrier}-point{23, iBarrier}) * R1;
        n = (point{26, iBarrier}-point{24, iBarrier}) + (point{25, iBarrier}-point{24, iBarrier});
        n = n/vecnorm(n);
        point{27, iBarrier} = point{24, iBarrier} + params.R2(iBarrier)*n;

        point{28, iBarrier} = point{1, iBarrier} + [3/4*params.BW(iBarrier), 0];

        a1 = atan2(point{26, iBarrier}(2)-point{23, iBarrier}(2), point{26, iBarrier}(1)-point{23, iBarrier}(1));
        point{29, iBarrier} = point{23, iBarrier} + [cos((a1+pi)/2), sin((a1+pi)/2)] * vecnorm(point{26, iBarrier} - point{23, iBarrier});

        point{30, iBarrier} = point{22, iBarrier}/vecnorm(point{22, iBarrier})*params.RRO;
        if params.FixAG
            % always same discretization
            gamma = beta - beta/(2*params.BN+3)*iBarrier*2;
            point{31, iBarrier} = [cos(gamma), sin(gamma)]*params.RAG;
        else
            % projection depending on barrier position
            point{31, iBarrier} = point{22, iBarrier}/vecnorm(point{22, iBarrier})*params.RAG;
        end

        % inner points left
        d = vecnormalize(point{4, iBarrier} - point{7, iBarrier})*vecnorm(point{7, iBarrier} - point{22, iBarrier})/4;
        point{41, iBarrier} = point{7, iBarrier} + d;

        alpha = atan2(point{41, iBarrier}(2), point{41, iBarrier}(1)-point{8, iBarrier}(1));
        L = vecnorm(point{41, iBarrier}-point{8, iBarrier});
        R1 = L/(2*cos(alpha));
        point{42, iBarrier} = point{8, iBarrier} + [R1, 0];

        a1shift = atan2(point{7, iBarrier}(2)-point{3, iBarrier}(2), point{7, iBarrier}(1)-point{3, iBarrier}(1));
        a2shift = atan2(point{6, iBarrier}(2)-point{3, iBarrier}(2), point{6, iBarrier}(1)-point{3, iBarrier}(1));
        ashift = a2shift - a1shift;
        a1 = atan2(point{41, iBarrier}(2)-point{42, iBarrier}(2), point{41, iBarrier}(1)-point{42, iBarrier}(1));
        
        point{43, iBarrier} = point{42, iBarrier} + [cos(a1+ashift), sin(a1+ashift)] * vecnorm(point{41, iBarrier} - point{42, iBarrier});
        point{44, iBarrier} = point{42, iBarrier} + [cos((a1+ashift+pi)/2), sin((a1+ashift+pi)/2)] * vecnorm(point{41, iBarrier} - point{42, iBarrier});

        % inner points right
        d = vecnormalize(point{24, iBarrier} - point{27, iBarrier})*vecnorm(point{7, iBarrier} - point{22, iBarrier})/8;
        point{51, iBarrier} = point{27, iBarrier} + d;

        alpha = atan2(point{51, iBarrier}(2), point{51, iBarrier}(1)-point{28, iBarrier}(1));
        L = vecnorm(point{51, iBarrier}-point{28, iBarrier});
        R1 = L/(2*cos(alpha));
        point{52, iBarrier} = point{28, iBarrier} + [R1, 0];

        a1shift = atan2(point{27, iBarrier}(2)-point{23, iBarrier}(2), point{27, iBarrier}(1)-point{23, iBarrier}(1));
        a2shift = atan2(point{26, iBarrier}(2)-point{23, iBarrier}(2), point{26, iBarrier}(1)-point{23, iBarrier}(1));
        ashift = a2shift - a1shift;
        a1 = atan2(point{51, iBarrier}(2)-point{52, iBarrier}(2), point{51, iBarrier}(1)-point{52, iBarrier}(1));
        
        point{53, iBarrier} = point{52, iBarrier} + [cos(a1+ashift), sin(a1+ashift)] * vecnorm(point{51, iBarrier} - point{52, iBarrier});
        point{54, iBarrier} = point{52, iBarrier} + [cos((a1+ashift+pi)/2), sin((a1+ashift+pi)/2)] * vecnorm(point{51, iBarrier} - point{52, iBarrier});
    end
    
    % sum of angles < rotor angle
    c(1) = 0.1*(sum(params.AngleBarrier) + sum(params.AngleCarrier) - 0.9*beta); 
    % no overlapping fillets 
    filletPadding = deg2rad(1);
    for iBarrier = 1:params.BN
        c(iBarrier+1) = atan2(point{25, iBarrier}(2), point{25, iBarrier}(1)) - atan2(point{5, iBarrier}(2), point{5, iBarrier}(1)) + filletPadding;
    end
    % no flipped curvature of carriers
    carrierPadding = 2e-4;
    for iBarrier = 1:params.BN
        c(iBarrier+1+params.BN) = point{21, iBarrier}(1) - point{26, iBarrier}(1) + carrierPadding;
    end
end