function [k_min, k_max, dk_dbeta] = channel_buckling_coefficient(beta, gamma, nu)
    % CHANNEL_BUCKLING_COEFFICIENT Two-term Ritz estimate for a plain channel.
    % beta = l/(n*b1), gamma = b2/b1, k = b1^2*t*sigma/(pi^2*D).
    % beta and gamma may be vectors. Output rows correspond to beta values;
    % columns correspond to gamma values. nu is a scalar (default 0.5).
    % Each k_min is the smaller eigenvalue at that beta and gamma.
    % Optional third output: analytical derivative of k_min with respect to beta.
    % Web: A1*sin(pi*y1/b1) + A2*sin(3*pi*y1/b1).
    % Both flanges: linear across their width, with junction compatibility.
    if nargin < 3, nu = 0.5; endif
    validateattributes(beta, {'numeric'}, {'real', 'finite', 'vector', 'nonempty', 'positive'});
    validateattributes(gamma, {'numeric'}, {'real', 'finite', 'vector', 'nonempty', 'nonnegative'});
    validateattributes(nu, {'numeric'}, {'real', 'finite', 'scalar'});

    if nu <= -1 || nu > 0.5
        error('Poisson ratio must satisfy -1 < nu <= 0.5.');
    endif

    beta = double(beta(:));
    gamma = double(gamma(:).');

    % det(K - k*G) = C2*k^2 - C1*k + C0 = 0.
    C2 = 1 + 40 * pi^2 * gamma.^3/3;
    C1 = 82 * beta.^2 + 20 + 2 ./ beta.^2 ...
        + (4 * pi^2 * gamma.^3/3) .* (90 * beta.^2 + 36 + 20 ./ beta.^2) ...
        + 80 * (1 - nu) * gamma;
    C0 = 81 * beta.^4 + 180 * beta.^2 + 118 + 20 ./ beta.^2 + 1 ./ beta.^4 ...
        + (4 * pi^2 * gamma.^3 ./ (3 * beta.^2) + 8 * (1 - nu) * gamma) ...
        .* (90 * beta.^2 + 36 + 10 ./ beta.^2);

    discriminant = C1.^2 - 4 * C2 .* C0;
    scale = max(C1.^2, 4 * C2 .* C0);

    if any(~isfinite(scale(:))) || any(discriminant(:) < -64 * eps * scale(:))
        error('Buckling roots cannot be resolved for these inputs.');
    endif

    discriminant = max(discriminant, 0); % Remove only roundoff-sized negatives.
    denominator = C1 + sqrt(discriminant);
    % Rationalized smaller root avoids subtracting two nearly equal numbers.
    k_min = 2 * C0 ./ denominator;
    k_max = denominator ./ (2 * C2);

    if nargout >= 3
        C1_prime = 164 * beta - 4 ./ beta.^3 ...
            + (4 * pi^2 * gamma.^3/3) .* (180 * beta - 40 ./ beta.^3);
        C0_prime = 324 * beta.^3 + 360 * beta - 40 ./ beta.^3 - 4 ./ beta.^5 ...
            + (4 * pi^2 * gamma.^3/3) .* (-72 ./ beta.^3 - 40 ./ beta.^5) ...
            + 8 * (1 - nu) * gamma .* (180 * beta - 20 ./ beta.^3);
        % Differentiate C2*k^2 - C1*k + C0 = 0; C2 is independent of beta.
        dk_dbeta = (C0_prime - C1_prime .* k_min) ./ sqrt(discriminant);
    endif

endfunction
