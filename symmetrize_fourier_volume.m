function out = symmetrize_fourier_volume(in)
%SYMMETRIZE_FOURIER_VOLUME Project onto real-source conjugate symmetry.
mirrored = conj(flip(flip(flip(in,1),2),3));
out = 0.5*(in + mirrored);
center = (size(in,1)+1)/2;
if ndims(in)==3
    out(center,center,center)=real(out(center,center,center));
else
    out(center,center,center,:)=real(out(center,center,center,:));
end
end
