function test_channel_minimum()
    nu = 0.5;
    beta = [0.4, 0.8, 1.2, 2];
    gamma = 0:0.1:1;
    % Check analytical derivatives against independent centered differences.
    [~, ~, derivative] = channel_buckling_coefficient(beta, gamma, nu);
    h = 1e-5;
    difference = (channel_buckling_coefficient(beta + h, gamma, nu) ...
        -channel_buckling_coefficient(beta - h, gamma, nu)) / (2 * h);
    assert(max(abs(derivative(:) - difference(:))) < 1e-6);
    [~, ~, web_derivative] = channel_buckling_coefficient(beta, 0, nu);
    assert(max(abs(web_derivative - (2 * beta(:) - 2 ./ beta(:).^3))) < 1e-10);

    result = channel_buckling_minimum(gamma, nu);
    assert(abs(result.beta_opt(1) - 1) < 1e-10);
    assert(abs(result.k_min(1) - 4) < 1e-10);
    assert(max(abs(result.dk_dbeta)) < 1e-8);
    % Check every root is a minimum and compare with a separate optimizer
    % and a broad grid outside the plot range used in the previous runner.
    grid_k = channel_buckling_coefficient(logspace(-2, 2, 10001), gamma, nu);

    for j = 1:numel(gamma)
        b = result.beta_opt(j);
        nearby = channel_buckling_coefficient(b * [0.999; 1.001], gamma(j), nu);
        assert(all(nearby >= result.k_min(j)));
        assert(result.k_min(j) <= min(grid_k(:, j)) + 1e-10);
        [independent_beta, independent_k] = fminbnd(...
            @(x) channel_buckling_coefficient(x, gamma(j), nu), ...
            0.1, 10, optimset('TolX', 1e-10));
        assert(abs(independent_beta - b) < 1e-6);
        assert(abs(independent_k - result.k_min(j)) < 1e-10);
    endfor

    fprintf('Channel minimization checks passed: derivatives, 11 stationary minima, and independent optimization.\n');
endfunction
