% amplitude/phase spectrum for real valued signals

function [yhat, dyhat_dy] = fourierForward(y, dim)
    arguments
        y {mustBeReal(y)}
        dim
    end
    % reorder signal such that first dimension is always time
    perm = 1:ndims(y);
    if dim ~= 1
        perm(1) = dim;
        perm(dim) = 1;
        y = permute(y, perm);
    end

    % check if last values ~= first values
    tol = 1e-6;
    if all(abs(y(1,:) - y(end, :)) < tol)
        warning('fourierForward:Periodicity', 'Your first and last values are the same with tolerance %g . For correct Fourier coefficients, do not pass the recurring last value.\n', tol);
    end

    N = size(y, 1);
    % Full FFT
    Y = fft(y, [], 1);
    sizeY = size(Y);

    % Positive frequencies
    if mod(N,2) == 0
        K = N/2 + 1;
    else
        K = (N + 1)/2;
    end

    % fft values to complex amplitude/phase
    yhat = Y(1:K, :) / N;
    yhat(2:end-1,:) = 2 * yhat(2:end-1,:);

    if nargout == 2
        k = (0:K-1)';
        n = reshape(0:(N-1), 1, 1, []);
        mytimer("fftder", "start")
        dyhat_dy = 1/N.*ones(size(yhat)).*exp(-1i.*2*pi.*k.*n/N);
        mytimer("fftder", "stop")
        dyhat_dy(2:end-1, :) = 2*dyhat_dy(2:end-1, :);
    end

    % restore original signal size
    yhat = reshape(yhat, [size(yhat,1), sizeY(2:end)]);
    if nargout == 2
        dyhat_dy = reshape(dyhat_dy, [size(yhat), N]);
    end

    % restore original dimension orders
    yhat = permute(yhat, perm);
    if nargout == 2
        dyhat_dy = permute(dyhat_dy, [perm, numel(perm)+1]);
    end

    % %% Jacobian
    % % FFT matrix
    % n = (0:N-1);
    % k = (0:K-1);
    % F = exp(-1j*2*pi/N * (k.' * n));
    % 
    % % Scaling matrix
    % S = ones(K,1) / N;
    % S(2:end-1) = 2/N;
    % if hasNyq
    %     S(end) = 1/N;
    % end
    % 
    % dyhat_dy = diag(S) * F;
end
