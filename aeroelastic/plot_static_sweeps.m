function fig = plot_static_sweeps(offset_results, speed_results, e_values, speed_values, p)
% Four panels: one parameter varies while the other stays at its baseline.
    fig = figure('name', 'Static aeroelastic parameter comparisons', ...
                 'position', [100, 100, 1100, 760]);
    % Fix the physical export size so fonts stay proportional at any DPI.
    set(fig, 'paperunits', 'inches', 'papersize', [11, 7.6], ...
        'paperposition', [0, 0, 11, 7.6], 'paperpositionmode', 'manual');
    panels = zeros(1, 4);
    labels = cell(1, 4);
    for panel = 1:4
        panels(panel) = subplot(2, 2, panel);
        hold on;
        if mod(panel, 2) == 1
            cases = offset_results;
            values = e_values;
            label_format = 'e = %g m';
            heading = sprintf('Offset comparison | V = %g m/s', p.V);
        else
            cases = speed_results;
            values = speed_values;
            label_format = 'V = %g m/s';
            heading = sprintf('Speed comparison | e = %g m', p.e);
        endif
        styles = {'-', '--', ':', '-.'};
        markers = {'none', 'o', 's', '^', 'd', 'v', '+'};
        colors = [0.24, 0.46, 0.65; 0.29, 0.57, 0.49; ...
                  0.70, 0.43, 0.30; 0.55, 0.42, 0.66; 0.65, 0.55, 0.25];
        labels{panel} = cell(1, numel(cases));
        for j = 1:numel(cases)
            r = cases{j};
            if panel <= 2
                values_y = r.theta*180/pi;
            else
                values_y = r.h;
            endif
            color = colors(mod(j-1, rows(colors))+1, :);
            style = styles{mod(j-1, numel(styles))+1};
            plot(r.y, values_y, 'linestyle', style, 'color', color);
            % After the four standard line styles, add sparse markers.
            if j > numel(styles)
                marker = markers{mod(floor((j-1)/numel(styles)), numel(markers)-1)+2};
                indices = unique([1:10:numel(r.y), numel(r.y)]);
                plot(r.y(indices), values_y(indices), 'linestyle', 'none', ...
                    'marker', marker, 'color', color, 'handlevisibility', 'off');
            endif
            labels{panel}{j} = sprintf(label_format, values(j));
        endfor
        if panel <= 2, ylabel('Twist [deg]'); else, ylabel('Deflection [m]'); endif
        xlabel('Span y [m]'); title(heading);
        xlim([0, p.b]); hold off;
    endfor
    apply_light_plot_style(fig);
    % Create legends after styling so they retain their own axes formatting.
    for panel = 1:4
        legend(panels(panel), labels{panel}, 'location', 'best', ...
               'box', 'off', 'fontsize', 6);
    endfor
    drawnow();
endfunction
