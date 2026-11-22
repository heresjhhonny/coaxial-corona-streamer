function ctx = fields2d_initialize(r_edges_cm,theta_edges_rad,options)
% Reusable cell-centered polar FV operators on a reflecting half-annulus.
% Diagonalizes the uniform-angle Neumann operator by orthonormal DCT-II;
% every angular mode leaves one radial tridiagonal system.
if nargin<3, options=struct; end
defaults=struct('epsilon_F_per_cm',8.85e-14,'pressure_Torr',760, ...
    'oxygen_fraction',0.2,'photo_A_per_cm2_Torr2',[2e-4,.005,1], ...
    'photo_lambda_per_cm_Torr',[.055,.15,1], ...
    'photo_order','discrete');
for name=fieldnames(options)'
    assert(isfield(defaults,name{1}),'Unknown fields option: %s',name{1});
    defaults.(name{1})=options.(name{1});
end
o=defaults; re=r_edges_cm(:); te=theta_edges_rad(:)';
assert(numel(re)>=3 && re(1)>0 && all(diff(re)>0) && all(isfinite(re)));
assert(numel(te)>=3 && all(diff(te)>0) && all(isfinite(te)));
dt=diff(te); dtheta=dt(1);
assert(max(abs(dt-dtheta))<1e-10*dtheta,'Angular cells must be uniform.');
assert(abs(te(1))<1e-12 && abs(te(end)-pi)<1e-12,'Require half-annulus theta=[0,pi].');
nr=numel(re)-1; nt=numel(te)-1; r=(re(1:end-1)+re(2:end))/2;
w=(re(2:end).^2-re(1:end-1).^2)/2; angle_metric=log(re(2:end)./re(1:end-1));
g=re(2:end-1)./diff(r); radial_diag=[g;0]+[0;g];
lambda=4*sin(pi*(0:nt-1)/(2*nt)).^2/dtheta^2;
base=radial_diag+angle_metric*lambda;
ginner=re(1)/(r(1)-re(1)); gouter=re(end)/(re(end)-r(end));
d=base; d(1,:)=d(1,:)+ginner;d(end,:)=d(end,:)+gouter;
ctx=struct('r_edges_cm',re,'theta_edges_rad',te,'r_cm',r, ...
    'theta_rad',(te(1:end-1)+te(2:end))/2,'nr',nr,'nt',nt, ...
    'dtheta',dtheta,'radial_weight_cm2',w,'volume_cm2',w*dtheta, ...
    'radial_conductance',g,'angle_metric',angle_metric, ...
    'angular_face_inverse_r_per_cm',angle_metric./diff(re), ...
    'angular_eigenvalue',lambda,'options',o, ...
    'poisson_factor',make_factor(d,-g), ...
    'poisson_inner_conductance',ginner,'poisson_outer_conductance',gouter, ...
    'photo_factors',{{}},'photo_robin_per_cm',zeros(2,nt,3));
phase=exp(-1i*pi*(0:nt-1)/(2*nt));
ctx.dct_phase=phase;
ctx.dct_scale=[1/(2*sqrt(nt)),ones(1,nt-1)/sqrt(2*nt)];
ctx.idct_scale=[2*sqrt(nt),ones(1,nt-1)*sqrt(2*nt)];
pO2=o.pressure_Torr*o.oxygen_fraction;
ctx.photo_k_per_cm=o.photo_lambda_per_cm_Torr*pO2;
ctx.photo_c_per_cm2=o.photo_A_per_cm2_Torr2*pO2^2;
assert(numel(ctx.photo_k_per_cm)==3 && all(ctx.photo_k_per_cm>0));
assert(numel(ctx.photo_c_per_cm2)==3 && all(ctx.photo_c_per_cm2>0));
if strcmp(o.photo_order,'discrete')
    nu=sqrt(lambda);
elseif strcmp(o.photo_order,'continuum')
    nu=(0:nt-1)*pi/(te(end)-te(1));
else
    error('photo_order must be discrete or continuum.');
end
ctx.photo_bessel_order=nu;
for j=1:3
    k=ctx.photo_k_per_cm(j);
    beta_inner=nu/re(1)+k*ratio_I_next(nu,k*re(1));
    beta_outer=nu/re(end)+k*ratio_K_previous(nu,k*re(end));
    assert(all(isfinite(beta_inner)) && all(isfinite(beta_outer)));
    % Eliminate the boundary face value from the homogeneous Robin law.
    gi=re(1)*beta_inner./(1+beta_inner*(r(1)-re(1)));
    go=re(end)*beta_outer./(1+beta_outer*(re(end)-r(end)));
    d=base+k^2*w;d(1,:)=d(1,:)+gi;d(end,:)=d(end,:)+go;
    ctx.photo_factors{j}=make_factor(d,-g);
    ctx.photo_robin_per_cm(:,:,j)=[beta_inner;beta_outer];
end
ctx.units='cm, V, s; rho/epsilon in V/cm^2; photo emission/source in cm^-3 s^-1';
end

function factor=make_factor(diagonal,offdiagonal)
[nr,nt]=size(diagonal); inverse_pivot=zeros(nr,nt); upper_ratio=zeros(nr-1,nt);
inverse_pivot(1,:)=1./diagonal(1,:);
upper_ratio(1,:)=offdiagonal(1)*inverse_pivot(1,:);
for i=2:nr
    pivot=diagonal(i,:)-offdiagonal(i-1)*upper_ratio(i-1,:);
    assert(all(pivot>0) && all(isfinite(pivot)),'Nonpositive modal pivot.');
    inverse_pivot(i,:)=1./pivot;
    if i<nr,upper_ratio(i,:)=offdiagonal(i)*inverse_pivot(i,:);end
end
factor=struct('inverse_pivot',inverse_pivot,'upper_ratio',upper_ratio, ...
    'lower',offdiagonal,'diagonal',diagonal);
end

function ratio=ratio_I_next(nu,x)
% Positive continued fraction for I_(nu+1)(x)/I_nu(x), avoiding I underflow.
ratio=zeros(size(nu)); depth=max(100,ceil(x)+50);
for j=depth:-1:1,ratio=1./(2*(nu+j)/x+ratio);end
end

function ratio=ratio_K_previous(nu,x)
% Stable positive upward recurrence; base orders stay in [0,2), so scaled
% Bessel values cannot overflow merely because the angular index is large.
whole=floor(nu); fraction=nu-whole;
ratio=besselk(fraction,x,1)./besselk(fraction+1,x,1);
small=whole==0;
ratio(small)=besselk(abs(nu(small)-1),x,1)./besselk(nu(small),x,1);
for j=1:max(whole)-1
    use=whole>=j+1;
    ratio(use)=1./(ratio(use)+2*(fraction(use)+j)/x);
end
end
