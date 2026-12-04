% Compare the smaller buckling eigenvalue versus beta = l/(n*b1).
% Edit these settings; each gamma gets its own curve on the same plot.
nu = 0.5;
beta_values = linspace(0.2, 3, 801);
gamma_values = [0.1, 0.2, 0.3, 0.4, 0.5]; % gamma = b2/b1
export_dpi = 300;
wait_for_enter = true;

project_dir = fileparts(mfilename('fullpath'));
addpath(project_dir);
addpath(fullfile(project_dir, '..', 'shared'));
output_dir = fullfile(project_dir, 'outputs');
if ~exist(output_dir, 'dir'), mkdir(output_dir); endif
[k_min, k_max] = channel_buckling_coefficient(beta_values, gamma_values, nu);

% Export exactly the data used for the curves, including gamma column labels.
data_path = fullfile(output_dir, 'channel_buckling.csv');
fid = fopen(data_path, 'w');
if fid < 0, error('Could not open %s for writing.', data_path); endif
unwind_protect
fprintf(fid, 'beta');

for j = 1:numel(gamma_values)
    fprintf(fid, ',k_min_gamma_%.6g', gamma_values(j));
endfor

fprintf(fid, '\n');
data = [beta_values(:), k_min];
row_format = [repmat('%.15g,', 1, columns(data) - 1), '%.15g\n'];
fprintf(fid, row_format, data.');
unwind_protect_cleanup
fclose(fid);
end_unwind_protect
fprintf('nu = %g; each curve uses the smaller eigenvalue at each beta.\n', nu);

for j = 1:numel(gamma_values)
    [minimum_k, index] = min(k_min(:, j));
    fprintf('gamma = %.3g: sampled curve minimum k = %.6g at beta = %.6g\n', ...
        gamma_values(j), minimum_k, beta_values(index));
endfor

fprintf('Saved curve data: %s\n', data_path);

if isempty(available_graphics_toolkits())
    fprintf('No graphics toolkit available: numerical curve data was saved.\n');
else
    fig = figure('name', 'Channel local buckling', 'position', [100, 100, 1000, 650]);
    set(fig, 'paperunits', 'inches', 'papersize', [10, 6.5], ...
        'paperposition', [0, 0, 10, 6.5], 'paperpositionmode', 'manual');
    hold on;
    colors = [0.24, 0.46, 0.65; 0.29, 0.57, 0.49; 0.70, 0.43, 0.30; ...
            0.55, 0.42, 0.66; 0.65, 0.55, 0.25];
    styles = {'-', '--', ':', '-.'};
    markers = {'o', 's', '^', 'd', '+'};
    labels = cell(1, numel(gamma_values));

    for j = 1:numel(gamma_values)
        color = colors(mod(j - 1, rows(colors)) + 1, :);
        plot(beta_values, k_min(:, j), ...
            'linestyle', styles{mod(j - 1, numel(styles)) + 1}, 'color', color);

        if j > numel(styles)
            indices = unique([1:40:numel(beta_values), numel(beta_values)]);
            plot(beta_values(indices), k_min(indices, j), ...
                'linestyle', 'none', 'marker', markers{mod(j - 5, numel(markers)) + 1}, ...
                'color', color, 'handlevisibility', 'off');
        endif

        labels{j} = sprintf('\\gamma = %g', gamma_values(j));
    endfor

    hold off;
    xlabel('\beta = l/(n b_1)');
    ylabel('Minimum buckling coefficient k');
    title(sprintf('Plain channel: two-term web approximation (\\nu = %g)', nu));
    xlim([min(beta_values), max(beta_values)]);
    ylim([0, 1.05 * max(k_min(:))]);
    apply_light_plot_style(fig);
    legend(labels, 'location', 'northeast', 'box', 'off', 'fontsize', 6);
    drawnow();
    image_path = fullfile(output_dir, 'channel_buckling.png');
    print(fig, image_path, '-dpng', sprintf('-r%d', export_dpi));
    fprintf('Saved plot: %s (%d DPI)\n', image_path, export_dpi);

    if wait_for_enter
        input('Press Enter to finish... ', 's');
    endif

endif
