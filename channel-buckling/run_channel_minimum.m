% Find beta_opt from dk/dbeta=0, then plot min_beta k versus gamma.
nu = 0.5;
gamma_values = 0:0.1:1;
export_dpi = 300;
wait_for_enter = true;

project_dir = fileparts(mfilename('fullpath'));
addpath(project_dir);
addpath(fullfile(project_dir, '..', 'shared'));
output_dir = fullfile(project_dir, 'outputs');
if ~exist(output_dir, 'dir'), mkdir(output_dir); endif
minimum_result = channel_buckling_minimum(gamma_values, nu);

fprintf('Continuous minimization over beta > 0, nu = %g\n', nu);
fprintf(' gamma      beta_opt          k_min          dk/dbeta\n');

for j = 1:numel(minimum_result.gamma)
    fprintf(' %4.1f     %12.8f    %12.8f    % .3e\n', ...
        minimum_result.gamma(j), minimum_result.beta_opt(j), ...
        minimum_result.k_min(j), minimum_result.dk_dbeta(j));
endfor

data_path = fullfile(output_dir, 'channel_buckling_minimum.csv');
fid = fopen(data_path, 'w');
if fid < 0, error('Could not open %s for writing.', data_path); endif
unwind_protect
fprintf(fid, 'gamma,beta_opt,k_min,dk_dbeta\n');
data = [minimum_result.gamma, minimum_result.beta_opt, ...
        minimum_result.k_min, minimum_result.dk_dbeta];
fprintf(fid, '%.15g,%.15g,%.15g,%.15g\n', data.');
unwind_protect_cleanup
fclose(fid);
end_unwind_protect
fprintf('Saved minimizing beta and k: %s\n', data_path);

if isempty(available_graphics_toolkits())
    fprintf('No graphics toolkit available: numerical results were saved.\n');
else
    fig = figure('name', 'Minimum channel buckling coefficient', ...
        'position', [100, 100, 1000, 650]);
    set(fig, 'paperunits', 'inches', 'papersize', [10, 6.5], ...
        'paperposition', [0, 0, 10, 6.5], 'paperpositionmode', 'manual');
    plot(minimum_result.gamma, minimum_result.k_min, '-o', ...
        'color', [0.24, 0.46, 0.65], 'markerfacecolor', 'white');
    xlabel('\gamma = b_2/b_1');
    ylabel('Minimum buckling coefficient k_{min}');
    title(sprintf('Minimum over \\beta > 0 (\\nu = %g)', nu));
    xlim([0, 1]);
    set(gca(), 'xtick', 0:0.1:1);
    ylim([0, 1.1 * max(minimum_result.k_min)]);
    apply_light_plot_style(fig);
    label_offset = 0.025 * max(minimum_result.k_min);

    for j = 1:numel(minimum_result.gamma)
        alignment = 'center';
        if j == 1, alignment = 'left'; endif
        if j == numel(minimum_result.gamma), alignment = 'right'; endif
        text(minimum_result.gamma(j), minimum_result.k_min(j) + label_offset, ...
            sprintf('%.3f', minimum_result.k_min(j)), ...
            'horizontalalignment', alignment, 'verticalalignment', 'bottom', ...
            'fontsize', 8, 'color', [0.3, 0.33, 0.37]);
    endfor

    drawnow();
    image_path = fullfile(output_dir, 'channel_buckling_minimum.png');
    print(fig, image_path, '-dpng', sprintf('-r%d', export_dpi));
    fprintf('Saved plot: %s (%d DPI)\n', image_path, export_dpi);
    if wait_for_enter, input('Press Enter to finish... ', 's'); endif
endif
