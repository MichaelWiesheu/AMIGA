

% integration of losses according to the Bertotti formula
% P = Physt + Peddy + Pexcess = 
% int{ khyst*f*B^2 + keddy *(f*B)^2 + kexcess*(f*B)^1.5 }


% deltaT, time length of signal, can be vectorized
function varargout = int_bertotti(spu, msh, deltaT, Az, args)
    arguments
        spu
        msh
        deltaT (:,1) double
        Az 
        args.khyst = 2e-3;      % hysteresis loss factor [~ W/kg]
        args.keddy = 5e-5;      % eddy current loss factor [~ W/kg]
        args.kexcess = 8e-4;    % excess loss factor [W/kg]
        args.density = 7650;    % [kg/m^3]
        args.length = 1;        % axial length [m]
        args.beta = 2;
    end

    % Ndof x Nel x nT
    Az_el = zeros([size(spu.connectivity), size(Az, 2)]);
    for iel = 1:msh.nel
        Az_el(:, iel, :) = Az(spu.connectivity(:, iel), :);
    end

    gradu = permute(spu.shape_function_gradients, [1,2,3,5,4]); % [dim, nquad, u, t, nel]
    jacdet = permute(msh.jacdet .* msh.quad_weights, [3,1,4,5,2]);
    gradNi_ai = sum(gradu.*permute(Az_el, [4,5,1,3,2]), 3);
    
    B_mag = (sum(gradNi_ai.^2, 1)).^0.5;
    Bcoeff = fourierForward(B_mag, 4);
    % fouerier coefficients
    Bhat = abs(Bcoeff);
    % ground frequencies
    fs = 1./reshape(deltaT, [], 1);
    % fourier frecquencies
    fourierfs = reshape(0:(size(Bhat, 4)-1), 1, 1, 1, []);
    f = fs.*fourierfs;
    
    Physt = args.density*args.length * sum(jacdet.*args.khyst.*f.*Bhat.^args.beta, [2,3,4,5]);
    Peddy = args.density*args.length * sum(jacdet.*args.keddy.*(f.*Bhat).^2, [2,3,4,5]);
    Pexcess = args.density*args.length * sum(jacdet.*args.kexcess.*(f.*Bhat).^1.5, [2,3,4,5]);
    
    if nargout <= 1
        varargout{1} = Peddy + Physt + Pexcess;
    elseif nargout == 3
        varargout{1} = Physt;
        varargout{2} = Peddy;
        varargout{3} = Pexcess;
    else
        error("Wrong number of output arguments");
    end

    % %% plot for validation
    % fMax = size(Bcoeff, 4);
    % T = deltaT(end);
    % Bcoeff = Bcoeff(:,:,:,1:fMax,:);
    % t_test = reshape(linspace(0, T, 200), 1, 1, 1, 1, 1, []);
    % freqs = reshape(0:size(Bcoeff, 4)-1, 1, 1, 1, [])/T;
    % % N = size(Az, 2);
    % % Brec = fourierInverse(Bcoeff, 4, N);
    % Brec = sum(real(Bcoeff.*exp(1i.*2*pi*freqs.*t_test)), 4);
    % 
    % figure(123)
    % clf
    % subplot(2,1,1);
    % q = randi(size(Bcoeff, 2));
    % e = randi(size(Bcoeff, 5));
    % time = linspace(0, T, size(B_mag, 4)+1);
    % time = time(1:end-1);
    % plot(time, squeeze(B_mag(1,q,1,:,e)))
    % xlabel("time");
    % ylabel("B amplitude");
    % title(sprintf("B of element %i at quadrature point %i", e, q))
    % hold on
    % scatter(squeeze(t_test), squeeze(Brec(1,q,1,1,e,:)))
    % subplot(2,1,2);
    % stem(0:size(Bhat, 4)-1,squeeze(Bhat(:, q, :, :, e)));
    % xlabel("fourier coefficient")
    % ylabel("B")

end
