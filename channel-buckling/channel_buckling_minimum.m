function result = channel_buckling_minimum(gamma, nu)
    % CHANNEL_BUCKLING_MINIMUM Minimize the lower eigenvalue over beta > 0.
    % Returns gamma, beta_opt, k_min and dk_dbeta as column vectors, plus nu.
    % This treats beta as continuous. A fixed-length member has discrete n.
    if nargin < 2, nu = 0.5; endif
    validateattributes(gamma, {'numeric'}, {'real', 'finite', 'vector', 'nonempty', 'nonnegative'});
    validateattributes(nu, {'numeric'}, {'real', 'finite', 'scalar'});

    if nu <= -1 || nu > 0.5
        error('Poisson ratio must satisfy -1 < nu <= 0.5.');
    endif

    gamma = double(gamma(:));
    result = struct('gamma', gamma, 'nu', nu, ...
        'beta_opt', zeros(size(gamma)), 'k_min', zeros(size(gamma)), ...
        'dk_dbeta', zeros(size(gamma)));
    options = optimset('TolX', 1e-12);

    for j = 1:numel(gamma)
        g = gamma(j);
        G = [1 + 4 * pi^2 * g^3/3, 4 * pi^2 * g^3; 4 * pi^2 * g^3, 1 + 12 * pi^2 * g^3];
        % K(beta) = beta^2*diag(1,81) + beta^-2*G + a constant matrix.
        % For a fixed amplitude vector, k = a*beta^2 + beta^-2 + c.
        % Its minimum is at beta=a^-1/4. Generalized eigenvalues bound a,
        % so every minimum lies inside the finite interval below.
        a = sort(eig(diag([1, 81]), G));
        beta_low = a(end)^(-1/4);
        beta_high = a(1)^(-1/4);

        % Bracket derivative zeros throughout that interval, not just near
        % an initial guess. Compare all stationary candidates and endpoints.
        grid = linspace(beta_low, beta_high, 1025);
        [~, ~, slope] = channel_buckling_coefficient(grid, g, nu);
        candidates = [beta_low, beta_high, grid(slope == 0)];
        crossings = find(slope(1:end - 1) .* slope(2:end) < 0);

        for index = crossings(:).'
            root = fzero(@(b) lower_branch_derivative(b, g, nu), ...
                [grid(index), grid(index + 1)], options);
            candidates(end + 1) = root;
        endfor

        candidates = unique(candidates);
        candidate_k = channel_buckling_coefficient(candidates, g, nu);
        [result.k_min(j), index] = min(candidate_k);
        result.beta_opt(j) = candidates(index);
        [~, ~, result.dk_dbeta(j)] = channel_buckling_coefficient(result.beta_opt(j), g, nu);
    endfor

endfunction

function derivative = lower_branch_derivative(beta, gamma, nu)
    [~, ~, derivative] = channel_buckling_coefficient(beta, gamma, nu);
endfunction
