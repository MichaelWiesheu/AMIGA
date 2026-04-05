function dbdPdP = int_D_DP_DP_gradv_v_Br_bot(spv, spg, msh, v, dCdP, d2CdP2, mat)

    vel = zeros(size(spv.connectivity));
    % dCdPel = zeros([size(spg.connectivity, 1), msh.ndim, size(dCdP, 3), msh.nel]);
    % d2CdP2el = zeros([size(spg.connectivity, 1), msh.ndim, size(dCdP, 3), size(dCdP, 3), msh.nel]);
    for iel = 1:msh.nel
        vel(:, iel) = v(spv.connectivity(:, iel));
        % dCdPel(:, :, :, iel) = dCdP(spg.connectivity(:, iel), 1:msh.ndim, :);
        % d2CdP2el(:, :, :, :, iel) = d2CdP2(spg.connectivity(:, iel), 1:msh.ndim, :, :);
    end
    %  1  2 3 4 5 6 7 8 9    10 11
    % sum d e q i j k l el   p1 p2
    vel = permute(vel, [3,4,5,6,1,7,8,9,2]);
    % dCdP1 = permute(dCdPel, [5,2,6,7,8,9,1,10,4,3,11]);
    % dCdP2 = permute(dCdPel, [5,6,2,7,8,9,10,1,4,11,3]);
    % d2CdP2_12 = permute(d2CdP2el, [6,2,7,8,9,10,1,11,5,3,4]);

    % Definitions:
    jacdet = permute(msh.jacdet, [3,4,5,1,6,7,8,9,2]);
    weights = permute(msh.quad_weights, [3,4,5,1,6,7,8,9,2]);
    jacweights = jacdet.*weights;

    gradNi = permute(spv.shape_function_gradients, [1,5,6,2,3,7,8,9,4]);
    gradGk = permute(spg.shape_function_gradients, [1,5,6,2,7,8,3,9,4]);
    gradGl = permute(spg.shape_function_gradients, [1,5,6,2,7,8,9,3,4]);
    gradNivi = sum(gradNi.*vel, 5);

    DkdgradNivi = gradGk.*permute(gradNivi, [2,1,3,4,5,6,7,8,9]);
    DlegradNivi = gradGl.*permute(gradNivi, [3,2,1,4,5,6,7,8,9]);

    DkdDlegradNivi = gradGk.*permute(gradGl, [2,1,3,4,5,6,7,8,9]).*permute(gradNivi, [3,2,1,4,5,6,7,8,9]);
    DleDkdgradNivi = gradGl.*permute(gradGk, [3,2,1,4,5,6,7,8,9]).*permute(gradNivi, [2,1,3,4,5,6,7,8,9]);

    TrDkd = permute(gradGk, [2,1,3,4,5,6,7,8,9]);
    TrDle = permute(gradGl, [3,2,1,4,5,6,7,8,9]);

    TrDkdDle = TrDkd.*TrDle;
    TrDkdDle21 = TrDkdDle(:,2,1,:,:,:,:,:,:); % Temp value
    TrDkdDle(:,2,1,:,:,:,:,:,:) = TrDkdDle(:,1,2,:,:,:,:,:,:);  % Transpose d and e dimensions
    TrDkdDle(:,1,2,:,:,:,:,:,:) = TrDkdDle21;

    nu = mat.getReluctivity();
    alpha = mat.MagnetizationDirection(0,0); % assume constant magnetization
    Br_bot = nu*mat.Remanence * [-sin(alpha); cos(alpha)];

    b11 = sum(DleDkdgradNivi.*Br_bot, 1);
    b12 = sum(DkdDlegradNivi.*Br_bot, 1);
    b13 = -sum(DkdgradNivi.*Br_bot, 1).*TrDle;

    dbdCdC1 = sum((b11 + b12 + b13).*jacweights, 4);

    b21 = -sum(DlegradNivi.*Br_bot, 1).*TrDkd;
    b22 = sum(gradNivi.*Br_bot, 1).*TrDle.*TrDkd;
    b23 = -sum(gradNivi.*Br_bot, 1).*TrDkdDle;

    dbdCdC2 = sum((b21 + b22 + b23).*jacweights, 4);

    dbdCdC = dbdCdC1 + dbdCdC2;

    % dbdPdP1 = sum(dbdCdC.*dCdP1.*dCdP2, [2,3,7,8,9]);
    % dbdPdP1 = permute(dbdPdP1, [10,11,1,2,3,4,5,6,7,8,9]);

    dbdCdC = permute(dbdCdC, [7,2,8,3,9,1,4,5,6]); % k d l e n
    nd = msh.ndim;
    ne = msh.ndim;
    nk = size(spg.connectivity, 1);
    nl = size(spg.connectivity, 1);
    nel = msh.nel;
    dimk = repmat(permute(spg.connectivity, [1,3,4,5,2]),   1 , nd, nl, ne, 1);
    dimd = repmat(permute((1:msh.ndim)', [2,1]),            nk, 1 , nl, ne, nel);
    diml = repmat(permute(spg.connectivity, [3,4,1,5,2]),   nk, nd, 1 , ne, 1);
    dime = repmat(permute((1:msh.ndim)',    [2,3,4,1,5]), nk, nd, nl, 1 , nel);

    values = reshape(dbdCdC, [], 1);
    dimk = reshape(dimk, [], 1);
    dimd = reshape(dimd, [], 1);
    diml = reshape(diml, [], 1);
    dime = reshape(dime, [], 1);
    dbdCdC_tens = sptensor ([dimk, dimd, diml, dime], values, [spg.ndof, msh.ndim, spg.ndof, msh.ndim]);

    dbdPdP1 = double(ttt(sptensor(ttt(dbdCdC_tens, sptensor(dCdP(:,1:msh.ndim,:)), [1,2], [1,2])), sptensor(dCdP(:,1:msh.ndim,:)), [1,2], [1,2]));

    % contributions from first order derivatives

    db1dC = -sum(DkdgradNivi.*Br_bot, 1);
    db2dC = sum(Br_bot.*gradNivi, 1).*TrDkd;

    dbdC = sum((db1dC + db2dC).*jacweights, 4);

    % dKdPdP2 = sum(dbdC.*d2CdP2_12, [2,7,9]);
    % dKdPdP2 = permute(dKdPdP2, [10,11,1,2,3,4,5,6,7,8,9]);

    dbdC = permute(dbdC, [7,2,9,1,3,4,5,6,8]);
    dimk = repmat(permute(spg.connectivity, [1,3,2]),   1 , nd, 1);
    dimd = repmat(permute((1:msh.ndim)', [2,1]),        nk, 1 , nel);

    values = reshape(dbdC, [], 1);
    dimk = reshape(dimk, [], 1);
    dimd = reshape(dimd, [], 1);

    dbdC_tens = sptensor ([dimk, dimd], values, [spg.ndof, msh.ndim]);
    dbdPdP2 = double(ttt(dbdC_tens, sptensor(d2CdP2(:,1:msh.ndim,:,:)), [1,2], [1,2]));

    dbdPdP = dbdPdP1 + dbdPdP2;
end

% function varargout = int_D_DP_DP_gradv_v_Br_bot(spv, spg, msh, v, dCdP, d2CdP2, mat)
% 
%     % First order derivative
%     dbdC = int_D_DC_gradv_v_Br_bot(spv, spg, msh, mat, v);
%     % Second order derivative
%     dbdCdC = int_D_DC_DC_gradv_v_Br_bot(spv, spg, msh, mat, v);
% 
%     % Product rule
%     % dbdPdP1 = ttt(dbdC, sptensor(d2CdP2(:,1:msh.ndim,:,:)), [2,3], [1,2]);
%     dbdPdP1 = squeeze(sum(full(dbdC).*d2CdP2(:,1:msh.ndim,:,:), [1,2]));
% 
%     dbdPdP2 = ttt(sptensor(ttt(dbdCdC, sptensor(dCdP(:,1:msh.ndim,:)), [3,4], [1,2])), ...
%         sptensor(dCdP(:,1:msh.ndim,:)), [1,2], [1,2]);
% 
%     dbdPdP = dbdPdP1 + double(dbdPdP2);
% 
%     if (nargout == 1 || nargout == 0)
%         varargout{1} = dbdPdP;
%     elseif (nargout == 3)
%         [rows, cols, values] = find(dbdPdP);
%         varargout{1} = rows;
%         varargout{2} = cols;
%         varargout{3} = values;
%     else
%         error ('int_D_DP_DP_gradv_v_Br_bot: wrong number of output arguments')
%     end
% end
