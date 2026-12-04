function [k_cr, k_roots, modes] = plate_buckling_coefficient(beta, nu, terms)
    % PLATE_BUCKLING_COEFFICIENT Ritz buckling for a plate with one free edge.
    % x=0,l and y=0: simply supported; y=b: free.
    % beta=l/(n*b); Y=sum_j a_j*(y/b)^j, with terms=1,2,3.
    % Compression is POSITIVE; tension is NEGATIVE:
    % sigma_xx(y)=sigma*(2*y/b-1), with sigma>0 the free-edge compression.
    % Returns k_cr=b^2*t*sigma_cr/(pi^2*D), signed eigenvalues k_roots,
    % and one normalized amplitude vector per beta in the cell array modes.
    % Only positive eigenvalues belong to the prescribed loading direction.
    if nargin < 2, nu = 0.5; endif
    if nargin < 3, terms = 3; endif
    validateattributes(beta, {'numeric'}, {'real', 'finite', 'vector', 'nonempty', 'positive'});
    validateattributes(nu, {'numeric'}, {'real', 'finite', 'scalar'});
    validateattributes(terms, {'numeric'}, {'real', 'finite', 'scalar', 'integer', 'positive'});
    if nu <= -1 || nu > 0.5, error('Require -1 < nu <= 0.5.'); endif
    if terms > 3, error('Use 1, 2, or 3 terms.'); endif
    beta = double(beta(:));

    % Exact integrals in z=y/b for the polynomial basis phi_j=z^j.
    B = zeros(terms); C = B; M = B; G = B;

    for i = 1:terms

        for j = 1:terms
            s = i + j;

            if i >= 2 && j >= 2
                B(i, j) = i * (i - 1) * j * (j - 1) / (s - 3);
            endif

            C(i, j) = 2 * i * j / (s - 1) - nu * s;
            M(i, j) = 1 / (s + 1);
            G(i, j) = s / ((s + 1) * (s + 2)); % Integral of (2*z-1)*phi_i*phi_j.
        endfor

    endfor

    k_cr = Inf(numel(beta), 1);
    k_roots = NaN(numel(beta), terms);
    modes = cell(numel(beta), 1);

    for index = 1:numel(beta)
        q = (pi / beta(index))^2;
        S = B / q + C + q * M;
        % S*a = pi^2*k*G*a. G can be indefinite because stress changes sign.
        % Cholesky reduction gives a symmetric reciprocal eigenproblem.
        R = chol(S);
        reciprocal_matrix = R' \ G / R;
        reciprocal_matrix = (reciprocal_matrix + reciprocal_matrix') / 2;
        [vectors, values] = eig(reciprocal_matrix);
        mu = diag(values); % mu = 1/(pi^2*k).
        tolerance = 64 * eps * max(abs(mu));
        resolved = abs(mu) > tolerance;
        signed = Inf(size(mu));
        signed(resolved) = 1 ./ (pi^2 * mu(resolved));
        k_roots(index, :) = sort(signed).';
        positive = find(mu > tolerance);

        if ~isempty(positive)
            [largest_mu, selection] = max(mu(positive));
            k_cr(index) = 1 / (pi^2 * largest_mu);
            amplitude = R \ vectors(:, positive(selection));
            amplitude = amplitude / max(abs(amplitude));
            if sum(amplitude) < 0, amplitude = -amplitude; endif
            modes{index} = amplitude;
        endif

    endfor

endfunction
