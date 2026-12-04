function test_static_aeroelastic()
    p = struct('b', 5, 'c', 1, 'e', 0.1, 'EI', 1e6, 'GJ', 2e5, ...
        'rho', 1.225, 'q', 500, 'Cl0', 0.2, 'Clalpha', 2 * pi, ...
        'Cm0', -0.02, 'alpha_rigid', 0.05);
    y = linspace(0, p.b, 21);
    r = static_aeroelastic(p, y);
    k = sqrt(r.lambda_squared);
    F0 = p.q * p.c * (p.Cl0 + p.Clalpha * p.alpha_rigid) + r.K0 / p.e;
    F1 = -r.K0 / (p.e * cos(k * p.b));
    C0 = -F1 * cos(k * p.b) / (p.EI * k^4);
    C1 = -F1 * sin(k * p.b) / (p.EI * k^3);
    C2 = F1 / (2 * p.EI * k^2) + F0 * p.b^2 / (4 * p.EI);
    C3 = -F0 * p.b / (6 * p.EI);
    closed = F0 * y.^4 / (24 * p.EI) + F1 * cos(k * (p.b - y)) / (p.EI * k^4) ...
        +C3 * y.^3 + C2 * y.^2 + C1 * y + C0;
    assert(max(abs(r.h - closed)) < 1e-10);
    assert(abs(r.theta(1)) + abs(r.theta_prime(end)) < 1e-12);
    assert(abs(r.h(1)) + abs(r.h_prime(1)) + abs(r.h_second(end)) + abs(r.h_third(end)) < 1e-12);

    % Uncoupled case: uniform lift gives the known cantilever polynomial.
    p.e = 0; p.Cm0 = 0;
    r = static_aeroelastic(p, y);
    L = p.q * p.c * (p.Cl0 + p.Clalpha * p.alpha_rigid);
    exact = L * y.^2 .* (6 * p.b^2 - 4 * p.b * y + y.^2) / (24 * p.EI);
    assert(max(abs(r.h - exact)) < 1e-12);
    assert(all(r.theta == 0));
    % Zero coupling with a nonzero applied pitching moment.
    p.Cm0 = -0.02;
    r = static_aeroelastic(p, y);
    f = -p.q * p.c^2 * p.Cm0 / p.GJ;
    assert(max(abs(r.theta - f * (y.^2/2 - p.b * y))) < 1e-12);

    % Stabilizing coupling: compare against the hyperbolic analytic solution.
    p.e = -0.1;
    r = static_aeroelastic(p, y);
    a = sqrt(-r.lambda_squared);
    exact = r.K0 / (p.GJ * r.lambda_squared) * (1 - cosh(a * (p.b - y)) / cosh(a * p.b));
    assert(max(abs(r.theta - exact)) < 1e-12);
    assert(isinf(r.q_div));
    % Finite differences independently check both governing equations.
    z = 2; d = 0.01;
    r = static_aeroelastic(p, z + (-2:2) * d);
    fourth = (r.h(1) - 4 * r.h(2) + 6 * r.h(3) - 4 * r.h(4) + r.h(5)) / d^4;
    second = (r.theta(2) - 2 * r.theta(3) + r.theta(4)) / d^2;
    assert(abs(p.EI * fourth - r.L(3)) < 0.1);
    assert(abs(p.GJ * second + r.M_EA(3)) < 1e-5);

    p.q = 0;
    r = static_aeroelastic(p, y);
    assert(all(r.h == 0) && all(r.theta == 0));
    p.e = 0.1; p.q = pi^2 * p.GJ / (4 * p.b^2 * p.e * p.c * p.Clalpha);
    rejected = false;

    try
        static_aeroelastic(p, y);
    catch err
        rejected = strcmp(err.identifier, 'static_aeroelastic:divergence');
        end_try_catch
        assert(rejected);
        fprintf('Static aeroelastic checks passed.\n');
    endfunction
