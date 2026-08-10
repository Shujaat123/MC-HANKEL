function cfg=reconstruction_3D_figure_settings()
%RECONSTRUCTION_3D_FIGURE_SETTINGS Central settings for manuscript 3D plots.
%
% The important correction is that every method in one comparison uses:
%   1) the same physical axis limits derived from the ground-truth support;
%   2) the same absolute isosurface thresholds relative to ground truth;
%   3) an orthographic camera and cubic plot box;
%   4) a 2-by-2 layout for individual comparisons instead of a compressed
%      1-by-4 strip.

cfg=struct();

% Automatic physical field of view. The support is detected from the
% ground-truth magnitude and the final limits are symmetric about zero.
cfg.axis.mode='auto_ground_truth';  % 'auto_ground_truth' or 'fixed'
cfg.axis.fixed_limits=[-0.40 0.40]; % used only when mode='fixed'
cfg.axis.support_fraction=0.08;     % GT voxels >= 8% of max define support
cfg.axis.padding_fraction=0.10;     % 10% margin around detected support
cfg.axis.minimum_half_width=0.25;   % prevents excessive zoom
cfg.axis.rounding_step=0.05;        % gives clean limits such as +/-0.35
cfg.axis.tick_count=3;              % normally [-limit,0,+limit]

% Common absolute isosurfaces, referenced to max(ground truth).
cfg.surface.outer_fraction=0.20;
cfg.surface.inner_fraction=0.55;
cfg.surface.outer_alpha=0.27;
cfg.surface.inner_alpha=0.78;

% Camera and axes.
cfg.view.azimuth=38;
cfg.view.elevation=24;
cfg.view.projection='orthographic';
cfg.axes.font_name='Times New Roman';
cfg.axes.font_size=10;
cfg.axes.line_width=0.65;
cfg.axes.grid_alpha=0.16;

% Export sizes in screen pixels. Export resolution is controlled by the
% calling function; 600 dpi is recommended for final manuscript figures.
cfg.layout.individual_position=[70 40 1180 980];
cfg.layout.scenario_position=[35 60 1780 820];
cfg.layout.all_conditions_position=[25 25 1780 1520];
cfg.layout.source_position=[80 80 1260 610];

cfg.export.resolution=600;
end
