% Replace these illustrative values with your problem's real parameters.
p.b = 6; % Cantilever span [m]
p.c = 1.2; % Chord [m]
p.e = 0.1; % Signed aerodynamic offset [m]
p.EI = 2.5e5; % Bending rigidity [N m^2]
p.GJ = 5e4; % Torsional rigidity [N m^2]
p.rho = 1.225; % Air density [kg/m^3]
p.V = 50; % Baseline speed [m/s] used for the offset sweep
p.Cl0 = 0.2;
p.Clalpha = 2 * pi; % Lift curve slope [1/rad]
p.Cm0 = -0.03;
p.alpha_rigid = 2 * pi / 180; % Rigid angle of attack [rad]

% Edit these vectors to compare any number of values.
e_values = [0, 0.05, 0.10, 0.15, 0.20]; % Signed offsets [m], at p.V
speed_values = [20, 30, 40, 50, 60]; % Speeds [m/s], at p.e

export_dpi = 640;
project_dir = fileparts(mfilename('fullpath'));
output_dir = fullfile(project_dir, 'outputs');
if ~exist(output_dir, 'dir'), mkdir(output_dir); endif
export_path = fullfile(output_dir, 'static_comparisons.png');

addpath(project_dir);
addpath(fullfile(project_dir, '..', 'shared'));
result = static_aeroelastic(p);
fprintf('Illustrative parameters — replace with your own values.\n');
fprintf('Dynamic pressure: %.6g Pa\n', result.q);
fprintf('Divergence: q_div = %.6g Pa, V_div = %.6g m/s\n', result.q_div, result.V_div);
fprintf('Tip twist: %.6g rad (%.6g deg)\n', result.theta(end), result.theta(end) * 180 / pi);
fprintf('Tip deflection: %.6g m\n', result.h(end));
fprintf('Total lift: %.6g N; total torque about EA: %.6g N m\n', ...
    result.total_lift, result.total_torque);

validateattributes(e_values, {'numeric'}, {'real', 'finite', 'vector', 'nonempty'});
validateattributes(speed_values, {'numeric'}, {'real', 'finite', 'vector', 'nonempty', 'nonnegative'});
offset_results = cell(1, numel(e_values));
speed_results = cell(1, numel(speed_values));

for j = 1:numel(e_values)
    case_p = p;
    case_p.e = e_values(j);
    offset_results{j} = static_aeroelastic(case_p, result.y);
endfor

for j = 1:numel(speed_values)
    case_p = p;
    case_p.V = speed_values(j);
    speed_results{j} = static_aeroelastic(case_p, result.y);
endfor

fprintf('Calculated %d offset cases at V = %g m/s and %d speed cases at e = %g m.\n', ...
    numel(e_values), p.V, numel(speed_values), p.e);

if ~isempty(available_graphics_toolkits())
    fig = plot_static_sweeps(offset_results, speed_results, e_values, speed_values, p);
    print(fig, export_path, '-dpng', sprintf('-r%d', export_dpi));
    fprintf('Saved %s at %d DPI.\n', export_path, export_dpi);
endif

input('Press Enter to finish... ', 's');
