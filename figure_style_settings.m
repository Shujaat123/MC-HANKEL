function style = figure_style_settings()
%FIGURE_STYLE_SETTINGS Single-point font/style control for all manuscript figures.
%
% ========================================================================
% CHANGE ONLY THIS VALUE TO RESIZE ALL FIGURE TEXT
% ========================================================================
FONT_SCALE = 1.15;    % 1.00 = baseline; 1.15 = 15%% larger; 1.25 = 25%% larger
% ========================================================================
%
% After changing FONT_SCALE, run:
%   REGENERATE_FIGURES_ONLY
%
% This controls tick labels, x/y/z labels, legends, panel titles, main
% titles, colorbar ticks/labels, and 3D annotations.

style = struct();
style.font_scale = FONT_SCALE;
style.font_name = 'Times New Roman';

% Baseline sizes at FONT_SCALE = 1.00.
style.font.tick        = scaled(12,   FONT_SCALE);
style.font.label       = scaled(13,   FONT_SCALE);
style.font.legend      = scaled(11,   FONT_SCALE);
style.font.panel_title = scaled(13,   FONT_SCALE);
style.font.main_title  = scaled(16,   FONT_SCALE);
style.font.color_tick  = scaled(12,   FONT_SCALE);
style.font.color_label = scaled(13,   FONT_SCALE);
style.font.annotation  = scaled(11,   FONT_SCALE);
style.font.row_label   = scaled(13,   FONT_SCALE);

% Plot appearance. These are intentionally not strongly scaled with text.
style.axes_line_width = 1.0;
style.curve_line_width = 1.6;
style.marker_size = 7;
style.tick_direction = 'out';
style.export_resolution = 600;
end

function value = scaled(base_value, scale)
value = max(1, base_value * scale);
end
