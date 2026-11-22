function transformed = fields2d_dct(ctx,values,inverse)
% Orthonormal angular DCT-II using only base MATLAB FFT (no toolbox).
if nargin<3,inverse=false;end
assert(isequal(size(values),[ctx.nr,ctx.nt]));
if ~inverse
    spectrum=fft([values,fliplr(values)],[],2);
    transformed=real(spectrum(:,1:ctx.nt).*ctx.dct_phase).*ctx.dct_scale;
else
    spectrum=zeros(ctx.nr,2*ctx.nt);
    spectrum(:,1:ctx.nt)=values.*ctx.idct_scale.*conj(ctx.dct_phase);
    spectrum(:,ctx.nt+2:end)=conj(spectrum(:,ctx.nt:-1:2));
    spatial=ifft(spectrum,[],2);
    transformed=real(spatial(:,1:ctx.nt));
end
end
