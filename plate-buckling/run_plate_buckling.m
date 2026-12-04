% Compare the smallest positive buckling coefficients at one beta.
phi = 1; % Plate aspect ratio l/b.
n = 1; % Number of longitudinal half-waves.
nu = 0.25; % Poisson's ratio.

% Fill all three in SI to also print dimensional stresses.
E = []; % Young's modulus [Pa]
t = []; % Plate thickness [m]
b = []; % Plate width [m]; l = phi*b.

project_dir = fileparts(mfilename('fullpath'));
addpath(project_dir);
validateattributes(phi, {'numeric'}, {'real', 'finite', 'scalar', 'positive'});
validateattributes(n, {'numeric'}, {'real', 'finite', 'scalar', 'integer', 'positive'});
material_supplied = [~isempty(E), ~isempty(t), ~isempty(b)];

if any(material_supplied) &&~all(material_supplied)
    error('Fill all of E, t, and b, or leave all three empty.');
endif

beta = phi / n;
k_cr = zeros(1, 3);

for terms = 1:3
    k_cr(terms) = plate_buckling_coefficient(beta, nu, terms);
endfor

stress_multiplier = pi^2 * k_cr;

fprintf('beta = phi/n = %g, nu = %g\n', beta, nu);
fprintf('%-24s %14s %14s %14s\n', 'Approximation', '1 term', '2 terms', '3 terms');
fprintf('%-24s %14.8f %14.8f %14.8f\n', 'Smallest positive k', k_cr);
fprintf('%-24s %14.8f %14.8f %14.8f\n', 'sigma_cr / (D/(t*b^2))', stress_multiplier);

if all(material_supplied)
    validateattributes(E, {'numeric'}, {'real', 'finite', 'scalar', 'positive'});
    validateattributes(t, {'numeric'}, {'real', 'finite', 'scalar', 'positive'});
    validateattributes(b, {'numeric'}, {'real', 'finite', 'scalar', 'positive'});
    D = E * t^3 / (12 * (1 - nu^2));
    sigma_cr = stress_multiplier * D / (t * b^2);
    fprintf('%-24s %14.8g %14.8g %14.8g\n', 'sigma_cr [Pa]', sigma_cr);
    fprintf('%-24s %14.8g %14.8g %14.8g\n', 'sigma_cr [MPa]', sigma_cr / 1e6);
endif
