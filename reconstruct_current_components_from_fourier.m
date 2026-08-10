function [frame,magnitude,spatial_axis,components] = ...
    reconstruct_current_components_from_fourier(Jhat,D,spatial_grid_size)
%RECONSTRUCT_CURRENT_COMPONENTS_FROM_FOURIER Evaluate all three components.
n=size(Jhat,1);
assert(ndims(Jhat)==4 && size(Jhat,4)==3, ...
    'Jhat must be n-by-n-by-n-by-3.');
assert(spatial_grid_size>=n && mod(spatial_grid_size,2)==1, ...
    'Use an odd spatial_grid_size not smaller than the coefficient grid.');

components=zeros(spatial_grid_size,spatial_grid_size,spatial_grid_size,3);
magnitude_squared=zeros(spatial_grid_size,spatial_grid_size,spatial_grid_size);
for component=1:3
    value=real(synthesize(Jhat(:,:,:,component),spatial_grid_size));
    components(:,:,:,component)=value;
    magnitude_squared=magnitude_squared+value.^2;
end
magnitude=sqrt(magnitude_squared);
center=(spatial_grid_size+1)/2;
frame=magnitude(:,:,center);
a=double(D.a);
half=(spatial_grid_size-1)/2;
spatial_axis=(-half:half)*(a/spatial_grid_size);
end

function x=synthesize(c,output_size)
input_size=size(c,1);
padded=complex(zeros(output_size,output_size,output_size));
first=(output_size-input_size)/2+1;
last=first+input_size-1;
padded(first:last,first:last,first:last)=c;
x=fftshift(ifftn(ifftshift(padded)))*output_size^3;
end
