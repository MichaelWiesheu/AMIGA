
function f = int_maxwell_stress(spv, spa, msh, a, matMagnetic)

    a_el = a(spa.connectivity);
    jacdet = permute(msh.jacdet.*msh.quad_weights, [3,1,4,2]);

    % gradv = spv.shape_function_gradients;
    grada = spa.shape_function_gradients;
    
    Bx = sum(grada(2,:,:,:).*permute(a_el, [3,4,1,2]), 3);
    By = -sum(grada(1,:,:,:).*permute(a_el, [3,4,1,2]), 3);
    Bx = permute(Bx, [1,3,2,4]);
    By = permute(By, [1,3,2,4]);
    % B = (Bx.^2 + By.^2).^0.5;

    x = permute(msh.geo_map(1,:,:), [1,4,2,3]);
    y = permute(msh.geo_map(2,:,:), [1,4,2,3]);
    Ec = matMagnetic.getCoenergyDensity(Bx, By, x, y);
    [Hx, Hy] = matMagnetic.getMagneticFieldStrength(Bx, By, x, y);

    T = zeros(2,2,msh.nqn,msh.nel);
    T(1,1,:,:) = Hx.*Bx - Ec;
    T(1,2,:,:) = Hx.*By;
    T(2,1,:,:) = Hy.*Bx;
    T(2,2,:,:) = Hy.*By - Ec;

    Tgrada = sum(T.*permute(grada, [5,1,2,4,3]), 2);
    Tgrada = permute(Tgrada, [1,3,5,4,2]);

    values = sum(Tgrada.*jacdet, 2);

    rows = reshape(permute(spv.connectivity, [3,1,2]), [], 1);
    cols = ones(size(rows));
    values = reshape(values, [], 1);
    f = sparse(rows, cols, values, spv.ndof, 1);
end
