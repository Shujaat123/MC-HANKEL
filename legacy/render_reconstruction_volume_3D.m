function render_reconstruction_volume_3D(V,spatial_axis,reference_max, ...
    panel_title,varargin)
%RENDER_RECONSTRUCTION_VOLUME_3D Render one current-magnitude volume.
%
% For a fair comparison, pass the same reference_max and AxisLimits for all
% methods belonging to one source/noise/sampling condition.

parser=inputParser;
addParameter(parser,'OuterFraction',0.20,@(x) isnumeric(x)&&isscalar(x));
addParameter(parser,'InnerFraction',0.55,@(x) isnumeric(x)&&isscalar(x));
addParameter(parser,'OuterAlpha',0.27,@(x) isnumeric(x)&&isscalar(x));
addParameter(parser,'InnerAlpha',0.78,@(x) isnumeric(x)&&isscalar(x));
addParameter(parser,'AxisLimits',[],@isnumeric);
addParameter(parser,'TickCount',3,@(x) isnumeric(x)&&isscalar(x)&&x>=2);
addParameter(parser,'ShowCenterSlices',false,@islogical);
addParameter(parser,'ShowAxes',true,@islogical);
addParameter(parser,'ShowGrid',true,@islogical);
addParameter(parser,'ViewAzimuth',38,@(x) isnumeric(x)&&isscalar(x));
addParameter(parser,'ViewElevation',24,@(x) isnumeric(x)&&isscalar(x));
addParameter(parser,'Projection','orthographic',@(x) ischar(x)||isstring(x));
addParameter(parser,'FontName','Times New Roman',@(x) ischar(x)||isstring(x));
addParameter(parser,'FontSize',10,@(x) isnumeric(x)&&isscalar(x));
addParameter(parser,'LineWidth',0.65,@(x) isnumeric(x)&&isscalar(x));
addParameter(parser,'GridAlpha',0.16,@(x) isnumeric(x)&&isscalar(x));
parse(parser,varargin{:});
opt=parser.Results;

V=double(abs(V));
spatial_axis=double(spatial_axis(:));
assert(ndims(V)==3,'V must be a 3D volume.');
assert(all(size(V)==numel(spatial_axis)),'Axis/volume size mismatch.');
if reference_max<=eps, reference_max=max(V(:)); end
if reference_max<=eps, reference_max=1; end

limits=normalize_axis_limits(opt.AxisLimits,spatial_axis);
[X,Y,Z]=meshgrid(spatial_axis,spatial_axis,spatial_axis);
ax=gca;
hold(ax,'on');

outer_level=opt.OuterFraction*reference_max;
inner_level=opt.InnerFraction*reference_max;
outer=isosurface(X,Y,Z,V,outer_level);
inner=isosurface(X,Y,Z,V,inner_level);

if ~isempty(outer.vertices)
    p1=patch(ax,outer);
    isonormals(X,Y,Z,V,p1);
    set(p1,'FaceColor',[0.18 0.52 0.88], ...
        'EdgeColor','none','FaceAlpha',opt.OuterAlpha, ...
        'AmbientStrength',0.30,'DiffuseStrength',0.75, ...
        'SpecularStrength',0.22,'SpecularExponent',18);
end
if ~isempty(inner.vertices)
    p2=patch(ax,inner);
    isonormals(X,Y,Z,V,p2);
    set(p2,'FaceColor',[0.90 0.25 0.16], ...
        'EdgeColor','none','FaceAlpha',opt.InnerAlpha, ...
        'AmbientStrength',0.32,'DiffuseStrength',0.78, ...
        'SpecularStrength',0.28,'SpecularExponent',20);
end

if opt.ShowCenterSlices
    middle=spatial_axis((numel(spatial_axis)+1)/2);
    hs=slice(ax,X,Y,Z,V,middle,[],middle);
    set(hs,'EdgeColor','none','FaceAlpha',0.08);
    caxis(ax,[0 reference_max]);
end

if isempty(outer.vertices) && isempty(inner.vertices)
    text(ax,0,0,0,'Below common threshold', ...
        'HorizontalAlignment','center','FontName',opt.FontName, ...
        'FontSize',opt.FontSize);
end

xlim(ax,limits(1,:)); ylim(ax,limits(2,:)); zlim(ax,limits(3,:));
axis(ax,'vis3d');
daspect(ax,[1 1 1]);
pbaspect(ax,[1 1 1]);
view(ax,opt.ViewAzimuth,opt.ViewElevation);
try
    camproj(ax,char(opt.Projection));
catch
    axes(ax); %#ok<LAXES>
    camproj(char(opt.Projection));
end

set(ax,'FontName',char(opt.FontName),'FontSize',opt.FontSize, ...
    'LineWidth',opt.LineWidth,'Box','on','Layer','top', ...
    'GridAlpha',opt.GridAlpha,'XColor',[0.15 0.15 0.15], ...
    'YColor',[0.15 0.15 0.15],'ZColor',[0.15 0.15 0.15]);

if opt.ShowGrid
    grid(ax,'on');
else
    grid(ax,'off');
end

if opt.ShowAxes
    xlabel(ax,'x','FontName',char(opt.FontName));
    ylabel(ax,'y','FontName',char(opt.FontName));
    zlabel(ax,'z','FontName',char(opt.FontName));
    xticks(ax,make_ticks(limits(1,:),opt.TickCount));
    yticks(ax,make_ticks(limits(2,:),opt.TickCount));
    zticks(ax,make_ticks(limits(3,:),opt.TickCount));
    try
        xtickformat(ax,'%.2g'); ytickformat(ax,'%.2g'); ztickformat(ax,'%.2g');
    catch
        % xtickformat with an axes handle is unavailable in some old releases.
    end
else
    axis(ax,'off');
end

title(ax,panel_title,'FontWeight','bold','Interpreter','none', ...
    'FontName',char(opt.FontName),'FontSize',opt.FontSize+1);
camlight(ax,'headlight');
camlight(ax,'left');
lighting(ax,'gouraud');
hold(ax,'off');
end

function limits=normalize_axis_limits(value,spatial_axis)
if isempty(value)
    limits=repmat([spatial_axis(1) spatial_axis(end)],3,1);
elseif isequal(size(value),[1 2])
    limits=repmat(double(value),3,1);
elseif isequal(size(value),[3 2])
    limits=double(value);
else
    error('AxisLimits must be empty, 1-by-2, or 3-by-2.');
end
end

function ticks=make_ticks(limits,count)
if limits(1)<0 && limits(2)>0 && count==3
    ticks=[limits(1) 0 limits(2)];
else
    ticks=linspace(limits(1),limits(2),count);
end
end
