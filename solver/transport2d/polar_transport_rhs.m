function [rhs, boundary_integrated_flux, audit] = polar_transport_rhs(mesh, density, Efaces, mobility, opts)
%POLAR_TRANSPORT_RHS Conservative drift, species [e, positive, negative, meta].
% n: nr x nt x 4, cm^-3. Efaces.Er: (nr+1) x nt, V/cm;
% Efaces.Etheta: nr x (nt+1), V/cm (physical orthonormal component).
% mobility: [mu_e mu_p mu_n] [cm^2/(V s)], cell nr x nt x 3,
% or struct with Er/Etheta face arrays, each with three species planes.
% rhs: cm^-3/s; boundary_integrated_flux: outward particles/(axial cm s).
% Electrode inflow is zero; outflow is absorbing. Both theta cuts reflect.
% MUSCL/minmod FV replaces POSS in this reconstruction; no diffusion here.
if nargin<5, opts=struct(); end
if ~isfield(opts,'order'), opts.order=2; end
if ~isfield(opts,'minmod_beta'), opts.minmod_beta=1.5; end
assert(ismember(opts.order,[1 2]),'order must be 1 or 2.');
assert(opts.minmod_beta>=1 && opts.minmod_beta<=2,'minmod_beta outside [1,2].');
nr=mesh.nr; nt=mesh.ntheta; V=mesh.volume_cm2;
assert(isequal(size(density),[nr nt 4]),'Density shape must be nr x ntheta x 4.');
assert(all(isfinite(density(:))) && all(density(:)>=0),'Density must be finite and nonnegative.');
assert(isequal(size(Efaces.Er),[nr+1 nt]) && isequal(size(Efaces.Etheta),[nr nt+1]),'Bad Efaces shape.');
assert(all(isfinite(Efaces.Er(:))) && all(isfinite(Efaces.Etheta(:))),'Electric field is not finite.');
[mur,mut]=face_mobilities(mesh,mobility);
signs=[-1 1 -1]; rhs=zeros(size(density));
inner=zeros(1,4); outer=inner; balance=inner;
max_outflow_rate=0;
for s=1:3
    vr=signs(s)*mur(:,:,s).*Efaces.Er;
    vt=signs(s)*mut(:,:,s).*Efaces.Etheta;
    % Symmetry cuts are impermeable even if a supplied field has roundoff.
    vt(:,[1 end])=0;
    n=density(:,:,s);
    [sr,st]=limited_slopes(mesh,n,opts);
    % Each directional face state lies in [0,2*n]. This bound is used in CFL.
    rlo=n+sr.*(mesh.r_edges_cm(1:end-1)-mesh.r_centers_cm);
    rhi=n+sr.*(mesh.r_edges_cm(2:end)-mesh.r_centers_cm);
    tlo=n+st.*(mesh.theta_edges_rad(1:end-1)-mesh.theta_centers_rad);
    thi=n+st.*(mesh.theta_edges_rad(2:end)-mesh.theta_centers_rad);
    left=zeros(nr+1,nt); right=left;
    left(2:end,:)=rhi; right(1:end-1,:)=rlo;
    Fr=(max(vr,0).*left+min(vr,0).*right).*mesh.radial_face_cm;
    below=zeros(nr,nt+1); above=below;
    below(:,2:end)=thi; above(:,1:end-1)=tlo;
    Ft=(max(vt,0).*below+min(vt,0).*above).*mesh.theta_face_cm;
    rhs(:,:,s)=-(diff(Fr,1,1)+diff(Ft,1,2))./V;
    inner(s)=-sum(Fr(1,:)); outer(s)=sum(Fr(end,:));
    balance(s)=sum(sum(rhs(:,:,s).*V))+inner(s)+outer(s);
    outward=max(vr(2:end,:),0).*mesh.radial_face_cm(2:end,:) ...
        +max(-vr(1:end-1,:),0).*mesh.radial_face_cm(1:end-1,:) ...
        +max(vt(:,2:end),0).*mesh.theta_face_cm(:,2:end) ...
        +max(-vt(:,1:end-1),0).*mesh.theta_face_cm(:,1:end-1);
    max_outflow_rate=max(max_outflow_rate,max(outward(:)./V(:)));
end
% Fourth species is neutral and immobile in the target reaction scheme.
boundary_integrated_flux=inner+outer;
amplification=opts.order; % first-order: n_face=n; MUSCL bounded by 2*n.
if max_outflow_rate>0
    dt_positive=1/(amplification*max_outflow_rate);
else
    dt_positive=Inf;
end
audit=struct('species',{{'e','positive','negative','metastable'}}, ...
    'boundary_inner',inner,'boundary_outer',outer, ...
    'boundary_theta_low',zeros(1,4),'boundary_theta_high',zeros(1,4), ...
    'number_balance_residual',balance,'dt_positivity_s',dt_positive, ...
    'dt_recommended_s',0.9*dt_positive,'max_outflow_rate_s_inv',max_outflow_rate, ...
    'charge_boundary_C_per_cm_s',1.602176634e-19*dot([-1 1 -1 0],boundary_integrated_flux), ...
    'charge_balance_residual_C_per_cm_s',1.602176634e-19*dot([-1 1 -1 0],balance));
end

function [mr,mt]=face_mobilities(mesh,mu)
nr=mesh.nr; nt=mesh.ntheta;
if isstruct(mu)
    mr=mu.Er; mt=mu.Etheta;
    assert(isequal(size(mr),[nr+1 nt 3]) && isequal(size(mt),[nr nt+1 3]),'Bad face mobility shape.');
elseif isvector(mu) && numel(mu)==3
    mr=repmat(reshape(mu,1,1,3),nr+1,nt,1);
    mt=repmat(reshape(mu,1,1,3),nr,nt+1,1);
else
    assert(isequal(size(mu),[nr nt 3]),'Mobility must be a 3-vector, cell array, or face struct.');
    mr=zeros(nr+1,nt,3); mt=zeros(nr,nt+1,3);
    mr(2:nr,:,:)=0.5*(mu(1:end-1,:,:)+mu(2:end,:,:));
    mr(1,:,:)=mu(1,:,:); mr(end,:,:)=mu(end,:,:);
    mt(:,2:nt,:)=0.5*(mu(:,1:end-1,:)+mu(:,2:end,:));
    mt(:,1,:)=mu(:,1,:); mt(:,end,:)=mu(:,end,:);
end
assert(all(isfinite(mr(:))) && all(mr(:)>=0) && all(isfinite(mt(:))) && all(mt(:)>=0),'Invalid mobility.');
end

function [sr,st]=limited_slopes(mesh,n,opts)
sr=zeros(size(n)); st=sr;
if opts.order==1, return; end
r=mesh.r_centers_cm; t=mesh.theta_centers_rad;
if mesh.nr>2
    g0=diff(n,1,1)./diff(r);
    sr(2:end-1,:)=minmod3(opts.minmod_beta*g0(1:end-1,:), ...
        0.5*(g0(1:end-1,:)+g0(2:end,:)),opts.minmod_beta*g0(2:end,:));
end
if mesh.ntheta>2
    g0=diff(n,1,2)./diff(t);
    st(:,2:end-1)=minmod3(opts.minmod_beta*g0(:,1:end-1), ...
        0.5*(g0(:,1:end-1)+g0(:,2:end)),opts.minmod_beta*g0(:,2:end));
end
% Bound all four extrapolated states between zero and twice the cell average.
% This adds a positivity limiter; it is not post-step density clipping.
dr=max(mesh.r_edges_cm(2:end)-r,r-mesh.r_edges_cm(1:end-1));
dt=max(mesh.theta_edges_rad(2:end)-t,t-mesh.theta_edges_rad(1:end-1));
ar=abs(sr).*dr; at=abs(st).*dt;
scale=ones(size(n)); mask=ar>n; scale(mask)=n(mask)./ar(mask); sr=sr.*scale;
scale(:)=1; mask=at>n; scale(mask)=n(mask)./at(mask); st=st.*scale;
end

function c=minmod3(a,b,d)
c=zeros(size(a)); same=(a>0 & b>0 & d>0) | (a<0 & b<0 & d<0);
z=min(min(abs(a),abs(b)),abs(d)); c(same)=sign(a(same)).*z(same);
end
