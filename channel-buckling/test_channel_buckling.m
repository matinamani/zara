function test_channel_buckling()
    % Independent generalized-eigenvalue check against the quadratic solver.
    beta = [0.2, 0.6, 1, 1.5, 3];
    gamma = [0, 0.1, 0.3, 0.5, 1];
    nu = 0.5;
    [lower, upper] = channel_buckling_coefficient(beta, gamma, nu);
    assert(isequal(size(lower), [numel(beta), numel(gamma)]));

    for i = 1:numel(beta)

        for j = 1:numel(gamma)
            b = beta(i); g = gamma(j);
            K = [b^2 + 2 + 1 / b^2 + 4 * pi^2 * g^3 / (3 * b^2) + 8 * (1 - nu) * g, ...
                    4 * pi^2 * g^3 / b^2 + 24 * (1 - nu) * g; ...
                    4 * pi^2 * g^3 / b^2 + 24 * (1 - nu) * g, ...
                    81 * b^2 + 18 + 1 / b^2 + 12 * pi^2 * g^3 / b^2 + 72 * (1 - nu) * g];
            G = [1 + 4 * pi^2 * g^3/3, 4 * pi^2 * g^3; 4 * pi^2 * g^3, 1 + 12 * pi^2 * g^3];
            expected = sort(eig(K, G));
            assert(abs(lower(i, j) - expected(1)) < 1e-10 * max(1, expected(1)));
            assert(abs(upper(i, j) - expected(2)) < 1e-10 * max(1, expected(2)));
        endfor

    endfor

    % With gamma=0, recover the simply supported web mode and its minimum 4.
    web_only = channel_buckling_coefficient(beta, 0, nu);
    assert(max(abs(web_only - (beta(:).^2 + 2 + 1 ./ beta(:).^2))) < 1e-10);
    assert(abs(channel_buckling_coefficient(1, 0, nu) - 4) < 1e-12);
    assert(all(lower(:) > 0) && all(lower(:) <= upper(:)));
    assert(isequal(channel_buckling_coefficient(beta(:), gamma(:), nu), lower));
    fail('channel_buckling_coefficient(0, 0.2, 0.5)');
    fail('channel_buckling_coefficient(1, -0.2, 0.5)');
    fail('channel_buckling_coefficient(1, 0.2, 0.6)');
    fprintf('Channel buckling checks passed (25 generalized eigenproblems and web-only limit).\n');
endfunction
