function axis_limits=compute_reconstruction_display_limits( ...
    gt_volume,spatial_axis,varargin)
%COMPUTE_RECONSTRUCTION_DISPLAY_LIMITS Find a clean common 3D field of view.
%
% axis_limits is 3-by-2: [xmin xmax; ymin ymax; zmin zmax]. By default the
% limits are symmetric around the physical origin and identical in all
% dimensions, which gives a cubic, directly comparable plot box.

parser=inputParser;
addParameter(parser,'Mode','auto_ground_truth',@(x) ischar(x)||isstring(x));
addParameter(parser,'FixedLimits',[-0.40 0.40],@isnumeric);
addParameter(parser,'SupportFraction',0.08,@(x) isnumeric(x)&&isscalar(x)&&x>0&&x<1);
addParameter(parser,'PaddingFraction',0.10,@(x) isnumeric(x)&&isscalar(x)&&x>=0);
addParameter(parser,'MinimumHalfWidth',0.25,@(x) isnumeric(x)&&isscalar(x)&&x>0);
addParameter(parser,'RoundingStep',0.05,@(x) isnumeric(x)&&isscalar(x)&&x>0);
parse(parser,varargin{:});
opt=parser.Results;

axis_values=double(spatial_axis(:));
V=double(abs(gt_volume));
assert(ndims(V)==3,'gt_volume must be a 3D array.');
assert(all(size(V)==numel(axis_values)), ...
    'spatial_axis length must match all volume dimensions.');

if strcmpi(opt.Mode,'fixed')
    axis_limits=normalize_fixed_limits(opt.FixedLimits);
    return;
end

vmax=max(V(:));
if vmax<=eps
    half_width=min(max(abs(axis_values)),opt.MinimumHalfWidth);
else
    support=V>=opt.SupportFraction*vmax;
    if ~any(support(:))
        half_width=opt.MinimumHalfWidth;
    else
        [ix,iy,iz]=ind2sub(size(V),find(support));
        support_extent=max(abs([axis_values(ix);axis_values(iy);axis_values(iz)]));
        half_width=max(opt.MinimumHalfWidth, ...
            support_extent*(1+opt.PaddingFraction));
    end
end

% Round upward to a manuscript-friendly coordinate such as 0.30 or 0.35.
half_width=ceil((half_width-10*eps)/opt.RoundingStep)*opt.RoundingStep;

% The FFT grid is periodic over [-a/2,a/2); use the largest symmetric range
% that is actually represented by the supplied coordinate vector.
max_symmetric=min(abs(axis_values(1)),abs(axis_values(end)));
half_width=min(half_width,max_symmetric);
axis_limits=repmat([-half_width half_width],3,1);
end

function limits=normalize_fixed_limits(value)
value=double(value);
if isequal(size(value),[1 2])
    limits=repmat(value,3,1);
elseif isequal(size(value),[3 2])
    limits=value;
else
    error('FixedLimits must be 1-by-2 or 3-by-2.');
end
assert(all(limits(:,2)>limits(:,1)),'Each upper limit must exceed its lower limit.');
end
