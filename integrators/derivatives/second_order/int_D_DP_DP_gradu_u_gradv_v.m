function dKdPdP = int_D_DP_DP_gradu_u_gradv_v(spu, spv, spg, msh, u, v, dCdP, d2CdP2)

    uel = zeros(size(spu.connectivity));
    vel = zeros(size(spv.connectivity));
    % dCdPel = zeros([size(spg.connectivity, 1), msh.ndim, size(dCdP, 3), msh.nel]);
    % d2CdP2el = zeros([size(spg.connectivity, 1), msh.ndim, size(dCdP, 3), size(dCdP, 3), msh.nel]);
    for iel = 1:msh.nel
        uel(:, iel) = u(spu.connectivity(:, iel));
        vel(:, iel) = v(spv.connectivity(:, iel));
        % dCdPel(:, :, :, iel) = dCdP(spg.connectivity(:, iel), 1:msh.ndim, :);
        % d2CdP2el(:, :, :, :, iel) = d2CdP2(spg.connectivity(:, iel), 1:msh.ndim, :, :);
    end
    %  1  2 3 4 5 6 7 8 9    10 11
    % sum d e q i j k l el   p1 p2
    uel = permute(uel, [3,4,5,6,7,1,8,9,2]);
    vel = permute(vel, [3,4,5,6,1,7,8,9,2]);
    % dCdP1 = permute(dCdPel, [5,2,6,7,8,9,1,10,4,3,11]);
    % dCdP2 = permute(dCdPel, [5,6,2,7,8,9,10,1,4,11,3]);
    % d2CdP2_12 = permute(d2CdP2el, [6,2,7,8,9,10,1,11,5,3,4]);

    % Definitions:
    jacdet = permute(msh.jacdet, [3,4,5,1,6,7,8,9,2]);
    weights = permute(msh.quad_weights, [3,4,5,1,6,7,8,9,2]);
    jacweights = jacdet.*weights;

    gradNi = permute(spv.shape_function_gradients, [1,5,6,2,3,7,8,9,4]);
    gradNj = permute(spu.shape_function_gradients, [1,5,6,2,7,3,8,9,4]);
    gradGk = permute(spg.shape_function_gradients, [1,5,6,2,7,8,3,9,4]);
    gradGl = permute(spg.shape_function_gradients, [1,5,6,2,7,8,9,3,4]);
    gradNjuj = sum(gradNj.*uel, 6);
    gradNivi = sum(gradNi.*vel, 5);

    DkdgradNivi = gradGk.*permute(gradNivi, [2,1,3,4,5,6,7,8,9]);
    DlegradNivi = gradGl.*permute(gradNivi, [3,2,1,4,5,6,7,8,9]);
    DkdgradNjuj = gradGk.*permute(gradNjuj, [2,1,3,4,5,6,7,8,9]);
    DlegradNjuj = gradGl.*permute(gradNjuj, [3,2,1,4,5,6,7,8,9]);

    DkdDlegradNivi = gradGk.*permute(gradGl, [2,1,3,4,5,6,7,8,9]).*permute(gradNivi, [3,2,1,4,5,6,7,8,9]);
    DleDkdgradNivi = gradGl.*permute(gradGk, [3,2,1,4,5,6,7,8,9]).*permute(gradNivi, [2,1,3,4,5,6,7,8,9]);
    DkdDlegradNjuj = gradGk.*permute(gradGl, [2,1,3,4,5,6,7,8,9]).*permute(gradNjuj, [3,2,1,4,5,6,7,8,9]);
    DleDkdgradNjuj = gradGl.*permute(gradGk, [3,2,1,4,5,6,7,8,9]).*permute(gradNjuj, [2,1,3,4,5,6,7,8,9]);

    TrDkd = permute(gradGk, [2,1,3,4,5,6,7,8,9]);
    TrDle = permute(gradGl, [3,2,1,4,5,6,7,8,9]);

    TrDkdDle = TrDkd.*TrDle;
    TrDkdDle21 = TrDkdDle(:,2,1,:,:,:,:,:,:); % Temp value
    TrDkdDle(:,2,1,:,:,:,:,:,:) = TrDkdDle(:,1,2,:,:,:,:,:,:);  % Transpose d and e dimensions
    TrDkdDle(:,1,2,:,:,:,:,:,:) = TrDkdDle21;

    K11 = sum(jacweights.*sum(DleDkdgradNivi.*gradNjuj, 1), 4);
    K12 = sum(jacweights.*sum(DkdDlegradNivi.*gradNjuj, 1), 4);
    K13 = sum(jacweights.*sum(DkdgradNivi.*DlegradNjuj, 1), 4);
    K14 = sum(jacweights.*-sum(DkdgradNivi.*gradNjuj, 1).*TrDle, 4);

    dKdCdC1 = K11 + K12 + K13 + K14;

    K21 = sum(jacweights.*sum(DlegradNivi.*DkdgradNjuj, 1), 4);
    K22 = sum(jacweights.*sum(gradNivi.*DleDkdgradNjuj, 1), 4);
    K23 = sum(jacweights.*sum(gradNivi.*DkdDlegradNjuj, 1), 4);
    K24 = sum(jacweights.*-sum(gradNivi.*DkdgradNjuj, 1).*TrDle, 4);

    dKdCdC2 = K21 + K22 + K23 + K24;

    K31 = sum(jacweights.*-sum(DlegradNivi.*gradNjuj, 1).*TrDkd, 4);
    K32 = sum(jacweights.*-sum(gradNivi.*DlegradNjuj, 1).*TrDkd, 4);
    K33 = sum(jacweights.*sum(gradNivi.*gradNjuj, 1).*TrDle.*TrDkd, 4);
    K34 = sum(jacweights.*-sum(gradNivi.*gradNjuj, 1).*TrDkdDle, 4);

    dKdCdC3 = K31 + K32 + K33 + K34;

    dKdCdC = dKdCdC1 + dKdCdC2 + dKdCdC3;

    % multiplication not efficient for many parameters
    % dKdPdP1 = sum(dKdCdC.*dCdP1.*dCdP2, [2,3,7,8,9]);
    % dKdPdP1 = permute(dKdPdP1, [10,11,1,2,3,4,5,6,7,8,9]);

    dKdCdC = permute(dKdCdC, [7,2,8,3,9,1,4,5,6]); % k d l e n
    nd = msh.ndim;
    ne = msh.ndim;
    nk = size(spg.connectivity, 1);
    nl = size(spg.connectivity, 1);
    nel = msh.nel;
    dimk = repmat(permute(spg.connectivity, [1,3,4,5,2]),   1 , nd, nl, ne, 1);
    dimd = repmat(permute((1:msh.ndim)', [2,1]),            nk, 1 , nl, ne, nel);
    diml = repmat(permute(spg.connectivity, [3,4,1,5,2]),   nk, nd, 1 , ne, 1);
    dime = repmat(permute((1:msh.ndim)',    [2,3,4,1,5]), nk, nd, nl, 1 , nel);

    values = reshape(dKdCdC, [], 1);
    dimk = reshape(dimk, [], 1);
    dimd = reshape(dimd, [], 1);
    diml = reshape(diml, [], 1);
    dime = reshape(dime, [], 1);
    dKdCdC_tens = sptensor ([dimk, dimd, diml, dime], values, [spg.ndof, msh.ndim, spg.ndof, msh.ndim]);

    dKdPdP1 = double(ttt(sptensor(ttt(dKdCdC_tens, sptensor(dCdP(:,1:msh.ndim,:)), [1,2], [1,2])), sptensor(dCdP(:,1:msh.ndim,:)), [1,2], [1,2]));

    % contributions from first order derivatives

    dK1dC = sum(-jacweights.*sum(DkdgradNivi.*gradNjuj, 1), 4);
    dK2dC = sum(-jacweights.*sum(gradNivi.*DkdgradNjuj, 1), 4);
    dK3dC = sum(jacweights.*sum(gradNivi.*gradNjuj, 1).*TrDkd, 4);

    dKdC = dK1dC + dK2dC + dK3dC;

    % dKdPdP2 = sum(dKdC.*d2CdP2_12, [2,7,9]);
    % dKdPdP2 = permute(dKdPdP2, [10,11,1,2,3,4,5,6,7,8,9]);

    dKdC = permute(dKdC, [7,2,9,1,3,4,5,6,8]);
    dimk = repmat(permute(spg.connectivity, [1,3,2]),   1 , nd, 1);
    dimd = repmat(permute((1:msh.ndim)', [2,1]),        nk, 1 , nel);

    values = reshape(dKdC, [], 1);
    dimk = reshape(dimk, [], 1);
    dimd = reshape(dimd, [], 1);

    dKdC_tens = sptensor ([dimk, dimd], values, [spg.ndof, msh.ndim]);
    dKdPdP2 = double(ttt(dKdC_tens, sptensor(d2CdP2(:,1:msh.ndim,:,:)), [1,2], [1,2]));

    dKdPdP = dKdPdP1 + dKdPdP2;
end



% function varargout = int_D_DP_DP_gradu_u_nu_gradv_v(spu, spv, spg, msh, u, z, dCdP, d2CdP2, mat)
% 
%     % First order derivative
%     dKdC = int_D_DC_gradu_u_nu_gradv_v(spu, spv, spg, msh, u, z, mat);
% 
%     % Second order derivative
%     dKdCdC = int_D_DC_DC_gradu_u_nu_gradv_v(spu, spv, spg, msh, u, z, mat);
% 
%     % Product rule
%     dKdPdP1 = ttt(sptensor(dKdC), sptensor(d2CdP2(:,1:msh.ndim,:,:)), [1,2], [1,2]);
% 
%     dKdPdP2 = ttt(sptensor(ttt(dKdCdC, sptensor(dCdP(:,1:msh.ndim,:)), [3,4], [1,2])), ...
%         sptensor(dCdP(:,1:msh.ndim,:)), [1,2], [1,2]);
% 
%     dKdPdP = double(dKdPdP1 + dKdPdP2);
% 
%     if (nargout == 1 || nargout == 0)
%         varargout{1} = dKdPdP;
%     elseif (nargout == 3)
%         [rows, cols, values] = find(dKdPdP);
%         varargout{1} = rows;
%         varargout{2} = cols;
%         varargout{3} = values;
%     else
%         error ('int_D_DP_DP_gradu_u_nu_gradv_v: wrong number of output arguments')
%     end
% end
