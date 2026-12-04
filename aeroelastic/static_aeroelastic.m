function r = static_aeroelastic(p, y)
    % STATIC_AEROELASTIC Constant-property cantilever, static bending and twist.
    % p fields: b,c,e,EI,GJ,rho,Cl0,Clalpha,Cm0,alpha_rigid, and q OR V.
    % SI units; angles in radians; e is a signed distance in metres.
    % y is a vector of stations in [0,b]; defaults to 101 stations.
    % Returns distributions and derivatives, loads, totals, q_div and V_div.
    % Experimental bending sign: EI*h''''=+L; torsion GJ*theta''=-M_EA.
    names = {'b', 'c', 'e', 'EI', 'GJ', 'rho', 'Cl0', 'Clalpha', 'Cm0', 'alpha_rigid'};

    for j = 1:numel(names)
        name = names{j};

        if ~isfield(p, name)
            error('Missing parameter: %s', name);
        endif

        validateattributes(p.(name), {'numeric'}, {'real', 'finite', 'scalar'}, '', name);
    endfor

    for name = {'b', 'c', 'EI', 'GJ', 'rho'}
        if p.(name{1}) <= 0, error('%s must be positive.', name{1}); endif
    endfor

    if isfield(p, 'q') == isfield(p, 'V')
        error('Specify exactly one of p.q or p.V.');
    endif

    if isfield(p, 'q')
        validateattributes(p.q, {'numeric'}, {'real', 'finite', 'scalar', 'nonnegative'});
        q = p.q;
    else
        validateattributes(p.V, {'numeric'}, {'real', 'finite', 'scalar', 'nonnegative'});
        q = 0.5 * p.rho * p.V^2;
    endif

    if nargin < 2, y = linspace(0, p.b, 101); endif
    validateattributes(y, {'numeric'}, {'real', 'finite', 'vector', 'nonempty'});
    if any(y < 0 | y > p.b), error('Stations must lie in [0,b].'); endif

    coupling = p.e * p.c * p.Clalpha;
    q_div = Inf;

    if coupling > 0
        q_div = pi^2 * p.GJ / (4 * p.b^2 * coupling);
    endif

    if q >= q_div
        error('static_aeroelastic:divergence', ...
            'q >= q_div: outside the stable static branch (q_div = %.9g Pa).', q_div);
    endif

    if q / q_div > 0.95
        warning('Near divergence: twist is very sensitive to the parameters.');
    endif

    mu = q * coupling / p.GJ; % Signed lambda squared, in 1/m^2.
    K0 = -q * p.c^2 * p.Cm0 - p.e * q * p.c * (p.Cl0 + p.Clalpha * p.alpha_rigid);
    forcing = K0 / p.GJ;
    twist = @(s) twist_value(s, mu, forcing, p.b);
    lift = @(s) q * p.c * (p.Cl0 + p.Clalpha * (p.alpha_rigid + twist(s)));
    integrate = @(fn, a, b) integral_segment(fn, a, b);

    r = struct('y', y, 'q', q, 'V', sqrt(2 * q / p.rho), ...
        'q_div', q_div, 'V_div', sqrt(2 * q_div / p.rho), ...
        'lambda_squared', mu, 'K0', K0);
    [r.theta, r.theta_prime] = twist_value(y, mu, forcing, p.b);
    r.theta_second = forcing - mu * r.theta;
    r.L = lift(y);
    r.M_EA = q * p.c^2 * p.Cm0 + p.e * r.L;
    r.h = zeros(size(y)); r.h_prime = r.h;
    r.h_second = r.h; r.h_third = r.h;
    % Exact cantilever Green function, integrated with adaptive quadrature.
    % This avoids cancellation of lambda^-4 terms near zero coupling.
    for j = 1:numel(y)
        z = y(j);
        r.h(j) = (integrate(@(s) s.^2 .* (3 * z - s) .* lift(s) / 6, 0, z) ...
            +integrate(@(s) z^2 * (3 * s - z) .* lift(s) / 6, z, p.b)) / p.EI;
        r.h_prime(j) = (integrate(@(s) s.^2 .* lift(s) / 2, 0, z) ...
            +integrate(@(s) (z * s - z^2/2) .* lift(s), z, p.b)) / p.EI;
        r.h_second(j) = integrate(@(s) (s - z) .* lift(s), z, p.b) / p.EI;
        r.h_third(j) = -integrate(lift, z, p.b) / p.EI;
    endfor

    r.h_fourth = r.L / p.EI;
    r.total_lift = integrate(lift, 0, p.b);
    r.root_lift_moment = integrate(@(s) s .* lift(s), 0, p.b);
    r.total_torque = integrate(@(s) q * p.c^2 * p.Cm0 + p.e * lift(s), 0, p.b);
endfunction

function [theta, derivative] = twist_value(y, mu, f, b)

    if mu == 0
        theta = f * (y.^2/2 - b * y);
        derivative = f * (y - b);
    elseif mu > 0
        k = sqrt(mu);
        theta = -2 * f * (sin(k * y / 2) / k) .* (sin(k * (2 * b - y) / 2) / k) / cos(k * b);
        derivative = -f * sin(k * (b - y)) / (k * cos(k * b));
    else
        k = sqrt(-mu);
        % Ratios in exponential form avoid overflow for large k*b.
        theta = -f / k^2 * (-expm1(-k * y)) .* ...
            (-expm1(-k * (2 * b - y))) / (1 + exp(-2 * k * b));
        derivative = -f / k * exp(-k * y) .* (-expm1(-2 * k * (b - y))) / (1 + exp(-2 * k * b));
    endif

endfunction

function value = integral_segment(fn, a, b)

    if a == b
        value = 0;
    else
        value = quadgk(fn, a, b, 'AbsTol', 1e-10, 'RelTol', 1e-9);
    endif

endfunction
