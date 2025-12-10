function varargout = int_D_DC_DC_gradu_u_gradv_v(spu, spv, spg, msh, u, v)

    uel = zeros(size(spu.connectivity));
    vel = zeros(size(spv.connectivity));
    for iel = 1:msh.nel
        uel(:, iel) = u(spu.connectivity(:, iel));
        vel(:, iel) = v(spv.connectivity(:, iel));
    end
    uel = permute(uel, [3,4,5,6,7,1,8,9,2]);
    vel = permute(vel, [3,4,5,6,1,7,8,9,2]);
    %  1  2 3 4 5 6 7 8 9
    % sum d e q i j k l el

    % Definitions:
    jacdet = permute(msh.jacdet, [3,4,5,1,6,7,8,9,2]);
    weights = permute(msh.quad_weights, [3,4,5,1,6,7,8,9,2]);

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


    K11 = sum(weights.*sum(DleDkdgradNivi.*gradNjuj, 1).*jacdet, 4);
    K12 = sum(weights.*sum(DkdDlegradNivi.*gradNjuj, 1).*jacdet, 4);
    K13 = sum(weights.*sum(DkdgradNivi.*DlegradNjuj, 1).*jacdet, 4);
    K14 = sum(-weights.*sum(DkdgradNivi.*gradNjuj, 1).*jacdet.*TrDle, 4);

    dKdCdC1 = K11 + K12 + K13 + K14;

    K21 = sum(weights.*sum(DlegradNivi.*DkdgradNjuj, 1).*jacdet, 4);
    K22 = sum(weights.*sum(gradNivi.*DleDkdgradNjuj, 1).*jacdet, 4);
    K23 = sum(weights.*sum(gradNivi.*DkdDlegradNjuj, 1).*jacdet, 4);
    K24 = sum(-weights.*sum(gradNivi.*DkdgradNjuj, 1).*jacdet.*TrDle, 4);

    dKdCdC2 = K21 + K22 + K23 + K24;

    K31 = sum(-weights.*sum(DlegradNivi.*gradNjuj, 1).*jacdet.*TrDkd, 4);
    K32 = sum(-weights.*sum(gradNivi.*DlegradNjuj, 1).*jacdet.*TrDkd, 4);
    K33 = sum(weights.*sum(gradNivi.*gradNjuj, 1).*jacdet.*TrDle.*TrDkd, 4);
    K34 = sum(-weights.*sum(gradNivi.*gradNjuj, 1).*jacdet.*TrDkdDle, 4);

    dKdCdC3 = K31 + K32 + K33 + K34;

    values = dKdCdC1 + dKdCdC2 + dKdCdC3;

    nd = msh.ndim;
    ne = msh.ndim;
    ni = 1; %size(spv.connectivity, 1);
    nj = 1; %size(spu.connectivity, 1);
    nk = size(spg.connectivity, 1);
    nl = size(spg.connectivity, 1);
    nel = msh.nel;

    values = permute(values, [5,6,7,2,8,3,9,1,4]);

    % dimi = repmat(permute(spv.connectivity, [1,3,4,5,6,7,2]), 1 , nj, nk, nd, nl, ne, 1);
    % dimj = repmat(permute(spu.connectivity, [3,1,4,5,6,7,2]), ni, 1 , nk, nd, nl, ne, 1);
    dimk = repmat(permute(spg.connectivity, [3,4,1,5,6,7,2]), ni, nj, 1 , nd, nl, ne, 1);
    dimd = repmat(permute((1:msh.ndim)',    [2,3,4,1]),       ni, nj, nk, 1 , nl, ne, nel);
    diml = repmat(permute(spg.connectivity, [3,4,5,6,1,7,2]), ni, nj, nk, nd, 1 , ne, 1);
    dime = repmat(permute((1:msh.ndim)',    [2,3,4,5,6,1]),   ni, nj, nk, nd, nl, 1 , nel);

    values = reshape(values, [], 1);
    dimd = reshape(dimd, [], 1);
    dime = reshape(dime, [], 1);
    % dimi = reshape(dimi, [], 1);
    % dimj = reshape(dimj, [], 1);
    dimk = reshape(dimk, [], 1);
    diml = reshape(diml, [], 1);


    if (nargout == 1 || nargout == 0)
        varargout{1} = sptensor ([dimk, dimd, diml, dime], values, [spg.ndof, msh.ndim, spg.ndof, msh.ndim]);
    elseif (nargout == 2)
        varargout{1} = [dimk, dimd, diml, dime];
        varargout{2} = values;
    else
        error ('int_D_DC_DC_gradu_u_gradv_v: wrong number of output arguments')
    end
end
