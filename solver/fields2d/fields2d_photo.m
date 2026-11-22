function [Sph,info,components] = fields2d_photo(ctx,I)
% I is already photon emission = 0.06*0.038*Si, in cm^-3 s^-1.
% Full mode-dependent free-space Robin conditions; not an m=0 approximation.
assert(isequal(size(I),[ctx.nr,ctx.nt]) && all(isfinite(I),'all') && all(I>=0,'all'));
source=ctx.radial_weight_cm2.*fields2d_dct(ctx,I);
Sph=zeros(ctx.nr,ctx.nt);minima=zeros(1,3);residual=zeros(1,3);
if nargout>2,components=zeros(ctx.nr,ctx.nt,3);end
for j=1:3
    rhs=ctx.photo_c_per_cm2(j)*source;
    modal=fields2d_tridiagonal(ctx.photo_factors{j},rhs);
    component=fields2d_dct(ctx,modal,true);Sph=Sph+component;
    if nargout>1
        minima(j)=min(component,[],'all');
        residual(j)=fields2d_modal_residual(ctx.photo_factors{j},modal,rhs);
    end
    if nargout>2,components(:,:,j)=component;end
end
assert(all(isfinite(Sph),'all'),'Nonfinite photoionization rate.');
if nargout>1
    info=struct('relative_linear_residual',residual,'minimum_component',minima, ...
        'minimum_total',min(Sph,[],'all'),'maximum_total',max(Sph,[],'all'), ...
        'negative_count',nnz(Sph<0),'bessel_order',ctx.options.photo_order);
end
% No clipping of negative values. Modal DtN + angular FV is an approximation
% of the continuum exterior; localized-source positivity must be audited.
end
