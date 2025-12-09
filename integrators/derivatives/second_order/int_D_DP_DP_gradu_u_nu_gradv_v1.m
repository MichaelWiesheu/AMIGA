function dKdPdP = int_D_DP_DP_gradu_u_nu_gradv_v1(spu, spv, spg, msh, u, v, dCdP, d2CdP2, mat)

    uel = zeros(size(spu.connectivity));
    vel = zeros(size(spv.connectivity));
    dCdPel = zeros([size(spg.connectivity, 1), msh.ndim, size(dCdP, 3), msh.nel]);
    d2CdP2el = zeros([size(spg.connectivity, 1), msh.ndim, size(dCdP, 3), size(dCdP, 3), msh.nel]);
    for iel = 1:msh.nel
        uel(:, iel) = u(spu.connectivity(:, iel));
        vel(:, iel) = v(spv.connectivity(:, iel));
        dCdPel(:, :, :, iel) = dCdP(spg.connectivity(:, iel), 1:msh.ndim, :);
        d2CdP2el(:, :, :, :, iel) = d2CdP2(spg.connectivity(:, iel), 1:msh.ndim, :, :);
    end
    %  1  2 3 4 5 6 7 8 9    10 11
    % sum d e q i j k l el   p1 p2
    uel = permute(uel, [3,4,5,6,7,1,8,9,2]);
    vel = permute(vel, [3,4,5,6,1,7,8,9,2]);
    dCdP1 = permute(dCdPel, [5,2,6,7,8,9,1,10,4,3,11]);
    dCdP2 = permute(dCdPel, [5,6,2,7,8,9,10,1,4,11,3]);
    d2CdP2_12 = permute(d2CdP2el, [6,2,7,8,9,10,1,11,5,3,4]);
    
    % Definitions:
    jacdet = permute(msh.jacdet, [3,4,5,1,6,7,8,9,2]);
    weights = permute(msh.quad_weights, [3,4,5,1,6,7,8,9,2]);
    
    gradNi = permute(spv.shape_function_gradients, [1,5,6,2,3,7,8,9,4]);
    gradNj = permute(spu.shape_function_gradients, [1,5,6,2,7,3,8,9,4]);
    gradGk = permute(spg.shape_function_gradients, [1,5,6,2,7,8,3,9,4]);
    gradGl = permute(spg.shape_function_gradients, [1,5,6,2,7,8,9,3,4]);
    
    DkdDlegradNi = gradGk.*permute(gradGl, [2,1,3,4,5,6,7,8,9]).*permute(gradNi, [3,2,1,4,5,6,7,8,9]);
    DkdDlegradNivi = sum(DkdDlegradNi.*vel, 5);
    DleDkdgradNi = permute(DkdDlegradNi, [1,3,2,4,5,6,8,7,9]);
    DleDkdgradNivi = sum(DleDkdgradNi.*vel, 5);
    
    DkdDlegradNj = gradGk.*permute(gradGl, [2,1,3,4,5,6,7,8,9]).*permute(gradNj, [3,2,1,4,5,6,7,8,9]);
    DkdDlegradNjuj = sum(DkdDlegradNj.*uel, 6);
    DleDkdgradNj = permute(DkdDlegradNj, [1,3,2,4,5,6,8,7,9]);
    DleDkdgradNjuj = sum(DleDkdgradNj.*uel, 6);
    
    DkdgradNi = gradGk.*permute(gradNi, [2,1,3,4,5,6,7,8,9]);
    DkdgradNivi = sum(DkdgradNi.*vel, 5);
    DlegradNi = permute(DkdgradNi, [1,3,2,4,5,6,8,7,9]);
    DlegradNivi = sum(DlegradNi.*vel, 5);
    DkdgradNj = gradGk.*permute(gradNj, [2,1,3,4,5,6,7,8,9]);
    DkdgradNjuj = sum(DkdgradNj.*uel, 6);
    DlegradNj = permute(DkdgradNj, [1,3,2,4,5,6,8,7,9]);
    DlegradNjuj = sum(DlegradNj.*uel, 6);
    
    TrDkd = permute(gradGk, [2,1,3,4,5,6,7,8,9]);
    TrDle = permute(gradGl, [3,2,1,4,5,6,7,8,9]);
    
    TrDkdDle = TrDkd.*TrDle;
    TrDkdDle21 = TrDkdDle(:,2,1,:,:,:,:,:,:); % Temp value
    TrDkdDle(:,2,1,:,:,:,:,:,:) = TrDkdDle(:,1,2,:,:,:,:,:,:);  % Transpose d and e dimensions
    TrDkdDle(:,1,2,:,:,:,:,:,:) = TrDkdDle21;
    
    gradNjuj = sum(gradNj.*uel, 6);
    gradNivi = sum(gradNi.*vel, 5);
    B_mag = (sum(gradNjuj.^2, 1)).^0.5;
    B_cond = 1e-8; % avoid zero division
    B_mag(B_mag<=B_cond) = B_cond;
    nu = mat.getReluctivity(B_mag);
    dnudB = mat.getNuPrime(B_mag);
    dnu2dB2 = mat.getd2nudB2(B_mag);
    
    dBdCkd = -sum(gradNjuj.*gradGk, 1).*permute(gradNjuj, [2,1,3,4,5,6,7,8,9])./B_mag;
    dBdCle = permute(dBdCkd, [1,3,2,4,5,6,8,7,9]);
    
    dBdCkddCle = 1./B_mag.*(sum(DlegradNjuj.*DkdgradNjuj, 1) ...
        + sum(gradNjuj.*DleDkdgradNjuj, 1) ...
        + sum(gradNjuj.*DkdDlegradNjuj, 1) ...
        - dBdCkd.*dBdCle);
    
    
    K11 = sum(weights.*nu.*sum(DleDkdgradNivi.*gradNjuj, 1).*jacdet, 4);
    K12 = sum(weights.*nu.*sum(DkdDlegradNivi.*gradNjuj, 1).*jacdet, 4);
    K13 = sum(weights.*nu.*sum(DkdgradNivi.*DlegradNjuj, 1).*jacdet, 4);
    K14 = sum(-weights.*nu.*sum(DkdgradNivi.*gradNjuj, 1).*jacdet.*TrDle, 4);
    K15 = sum(-weights.*dnudB.*dBdCle.*sum(DkdgradNivi.*gradNjuj, 1).*jacdet, 4);
    
    dKdCdC1 = K11 + K12 + K13 + K14 + K15;
    
    K21 = sum(weights.*nu.*sum(DlegradNivi.*DkdgradNjuj, 1).*jacdet, 4);
    K22 = sum(weights.*nu.*sum(gradNivi.*DleDkdgradNjuj, 1).*jacdet, 4);
    K23 = sum(weights.*nu.*sum(gradNivi.*DkdDlegradNjuj, 1).*jacdet, 4);
    K24 = sum(-weights.*nu.*sum(gradNivi.*DkdgradNjuj, 1).*jacdet.*TrDle, 4);
    K25 = sum(-weights.*dnudB.*dBdCle.*sum(gradNivi.*DkdgradNjuj, 1).*jacdet, 4);
    
    dKdCdC2 = K21 + K22 + K23 + K24 + K25;
    
    K31 = sum(-weights.*nu.*sum(DlegradNivi.*gradNjuj, 1).*jacdet.*TrDkd, 4);
    K32 = sum(-weights.*nu.*sum(gradNivi.*DlegradNjuj, 1).*jacdet.*TrDkd, 4);
    K33 = sum(weights.*nu.*sum(gradNivi.*gradNjuj, 1).*jacdet.*TrDle.*TrDkd, 4);
    K34 = sum(-weights.*nu.*sum(gradNivi.*gradNjuj, 1).*jacdet.*TrDkdDle, 4);
    K35 = sum(weights.*dnudB.*dBdCle.*sum(gradNivi.*gradNjuj, 1).*jacdet.*TrDkd, 4);
    
    dKdCdC3 = K31 + K32 + K33 + K34 + K35;
    
    K41 = sum(-weights.*dnudB.*dBdCkd.*sum(DlegradNivi.*gradNjuj, 1).*jacdet, 4);
    K42 = sum(-weights.*dnudB.*dBdCkd.*sum(gradNivi.*DlegradNjuj, 1).*jacdet, 4);
    K43 = sum(weights.*dnudB.*dBdCkd.*sum(gradNivi.*gradNjuj, 1).*jacdet.*TrDle, 4);
    K44 = sum(weights.*dnudB.*dBdCkddCle.*sum(gradNivi.*gradNjuj, 1).*jacdet, 4);
    K45 = sum(weights.*dnu2dB2.*dBdCle.*dBdCkd.*sum(gradNivi.*gradNjuj, 1).*jacdet, 4);
    
    dKdCdC4 = K41 + K42 + K43 + K44 + K45;
    
    dKdCdC = dKdCdC1 + dKdCdC2 + dKdCdC3 + dKdCdC4;
    
    dKdPdP1 = sum(dKdCdC.*dCdP1.*dCdP2, [2,3,7,8,9]);
    dKdPdP1 = permute(dKdPdP1, [10,11,1,2,3,4,5,6,7,8,9]);
    
    % contributions from first order derivatives
    
    dK1dC = -weights.*jacdet.*nu.*sum(DkdgradNivi.*gradNjuj, 1);
    dK2dC = -weights.*jacdet.*nu.*sum(gradNivi.*DkdgradNjuj, 1);
    
    dK3dC = weights.*jacdet.*nu.*sum(gradNivi.*gradNjuj, 1).*TrDkd;
    
    dK4dC = weights.*jacdet.*dnudB.*dBdCkd.*sum(gradNivi.*gradNjuj, 1);
    
    dKdC = sum(dK1dC + dK2dC + dK3dC + dK4dC, 4);
    
    dKdPdP2 = sum(dKdC.*d2CdP2_12, [2,7,9]);
    dKdPdP2 = permute(dKdPdP2, [10,11,1,2,3,4,5,6,7,8,9]);

    dKdPdP = dKdPdP1 + dKdPdP2;
end
