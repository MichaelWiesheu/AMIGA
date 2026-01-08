function [y, dy_dyhat] = fourierInverse(yhat, dim, N)

    % reorder signal such that first dimension is always time
    perm = 1:ndims(yhat);
    if dim ~= 1
        perm(1) = dim;
        perm(dim) = 1;
        yhat = permute(yhat, perm);
    end

    Y = yhat * N;
    Y(2:end-1, :) = Y(2:end-1, :) / 2;
    sizeY = size(Y);

    % Rebuild full spectrum
    if mod(N,2) == 0
        Yfull = cat(1, Y(:, :), conj(Y(end-1:-1:2, :)));
        K = N/2 + 1;
    else
        Yfull = cat(1, Y(:, :), conj(Y(end:-1:2, :)));
        K = (N + 1)/2;
    end
    size1 = size(yhat);
    assert(K==size1(perm(dim)))

    % Inverse FFT
    y = real(ifft(Yfull, [], 1));

    if nargout == 2
        k = reshape((0:K-1)', 1, 1, []);
        n = (0:(N-1))';
        mytimer("ifftder", "start")
        dy_dyhat = ones(size(y)).*exp(1i.*2*pi.*k.*n/N);
        mytimer("ifftder", "stop")
        if mod(N,2) == 1
            dy_dyhat(:, :, end) = 2*dy_dyhat(:, :, end);
        end
    end

    % restore original signal size
    y = reshape(y, [size(y,1), sizeY(2:end)]);
    if nargout == 2
        dy_dyhat = reshape(dy_dyhat, [size(y), K]);
    end

    % restore original dimension orders
    y = permute(y, perm);
    if nargout == 2
        dy_dyhat = permute(dy_dyhat, [perm, numel(perm)+1]);
    end
end
