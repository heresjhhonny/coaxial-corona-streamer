function J=radial_jacobian_exact(t,y,m,run)
% Jacobian of the UNMODIFIED radial_rhs, normalized variables and time in us.
% Exact linear Poisson/Helmholtz/source blocks avoid cancellation in numjac.
% Nonlinear reactions are differentiated on the original coefficient branch.
% MUSCL/minmod uses an active-branch generalized derivative (symmetric at
% equal nonzero slopes); no limiter, coefficient, residual, or state changes.
% At coefficient discontinuities a classical derivative does not exist: the
% derivative below is the original selected branch, not a smoothing.
n=m.nr; nv=8*n+1; d=reshape(y(1:4*n),n,4); phi=y(4*n+1:5*n);
V=run.V0+run.ramp_kV_us*1000*max(t-run.ramp_start_us,0);
E=radial_field(m,phi,V/m.voltage_scale);
ea=max(abs(E.cell),1e-12);
c=rebuild_reaction_coefficients(ea,m.A8_mode);
[ki_E,ka_E,km_E]=rate_derivatives(ea,c,m.A8_mode);
sgn=sign(E.cell).*(abs(E.cell)>1e-12);
ki_E=ki_E.*sgn;ka_E=ka_E.*sgn;km_E=km_E.*sgn;
ki=c.alpha_cm1.*c.speed_e_cm_s*m.time_scale_s;
ka=c.eta_cm1.*c.speed_e_cm_s*m.time_scale_s;
km=c.alpha_m_cm1.*c.speed_e_cm_s*m.time_scale_s;
be=c.beta_ei*m.density_scale*m.time_scale_s;
bi=c.beta_ii*m.density_scale*m.time_scale_s;
kd=c.kd*m.density_scale*m.time_scale_s;
kq=c.kq*c.O2_cm3*m.time_scale_s;
de=d(:,1);dp=d(:,2);dn=d(:,3);dm=d(:,4);
Z=sparse(n,n);D=@(v)spdiags(v,0,n,n);
J=sparse(nv,nv);
J(1:4*n,1:4*n)=[D(ki-ka-be*dp), D(-be*de), D(kd*dm), D(kd*dn); ...
    D(ki-be*dp), D(-be*de-bi*dn), D(-bi*dp), Z; ...
    D(ka), D(-bi*dn), D(-kd*dm-bi*dp), D(-kd*dn); ...
    D(km), Z, D(-kd*dm), D(-kd*dn-kq)];
% Exact face and cell electric-field derivative with respect to phi/Vscale.
F=sparse(n+1,n);F(1,1)=-m.voltage_scale/(m.r_cm(1)-m.r1_cm);
for i=1:n-1
    g=m.voltage_scale/(m.r_cm(i+1)-m.r_cm(i));
    F(i+1,i)=g;F(i+1,i+1)=-g;
end
F(end,end)=m.voltage_scale/(m.r2_cm-m.r_cm(end));
C=(F(1:n,:)+F(2:n+1,:))/2;
J(1:4*n,4*n+1:5*n)=m.time_scale_s*[D(de.*(ki_E-ka_E)); ...
    D(de.*ki_E);D(de.*ka_E);D(de.*km_E)]*C;
% Drift flux derivatives use exactly the original zero-inflow electrodes.
rows=(1:n)';B=sparse([rows;rows],[rows;rows+1], ...
    [1./m.volume_cm2_per_rad;-1./m.volume_cm2_per_rad],n,n+1);
W=spdiags(m.r_edges_cm,0,n+1,n+1);
last=sparse([1,1],[1,n+1],2*pi*[-m.r_edges_cm(1),m.r_edges_cm(end)],1,n+1);
charge_sign=[-1,1,-1];
for s=1:3
    vs=m.mu(s)*charge_sign(s)*m.time_scale_s;
    v=vs*E.face;
    [L,R]=reconstruction(d(:,s),m);
    left=L*d(:,s);right=R*d(:,s);
    Fd=sparse(n+1,n);
    Fd(2:n,:)=spdiags(max(v(2:n),0),0,n-1,n-1)*L+ ...
        spdiags(min(v(2:n),0),0,n-1,n-1)*R;
    Fd(1,1)=min(v(1),0);Fd(end,end)=max(v(end),0);
    fv=zeros(n+1,1);
    inner=left.*(v(2:n)>0)+right.*(v(2:n)<0)+ ...
        .5*(left+right).*(v(2:n)==0);
    fv(2:n)=inner;
    fv(1)=d(1,s)*((v(1)<0)+.5*(v(1)==0));
    fv(end)=d(end,s)*((v(end)>0)+.5*(v(end)==0));
    Fp=spdiags(fv*vs,0,n+1,n+1)*F;
    id=(s-1)*n+(1:n);
    J(id,id)=J(id,id)+B*W*Fd;
    J(id,4*n+1:5*n)=J(id,4*n+1:5*n)+B*W*Fp;
    J(end,id)=charge_sign(s)*(last*Fd);
    J(end,4*n+1:5*n)=J(end,4*n+1:5*n)+charge_sign(s)*(last*Fp);
end
% Poisson: exact normalized residual; q and accumulated outflow have no role.
ip=4*n+(1:n);Kinv=spdiags(1./full(diag(m.K)),0,n,n);
Q=Kinv*D(m.volume_cm2_per_rad*(m.e/m.eps0*m.density_scale/m.voltage_scale));
J(ip,1:n)=-Q;J(ip,n+(1:n))=Q;J(ip,2*n+(1:n))=-Q;
J(ip,ip)=-Kinv*m.K;
% Each q_j enters electron AND positive-ion normalized differential RHS as +1.
% q_j residual = D_H^-1 [A_j pO2^2 volume * yield*ts*ki(E)*ne - H_j*q_j].
for j=1:3
    iq=(4+j)*n+(1:n);
    J(1:n,iq)=speye(n);J(n+(1:n),iq)=speye(n);
    Hinv=spdiags(1./full(diag(m.H{j})),0,n,n);
    S=Hinv*D(m.Apo22(j)*m.volume_cm2_per_rad*m.photo_yield);
    J(iq,1:n)=S*D(ki);
    J(iq,ip)=S*D(de.*ki_E*m.time_scale_s)*C;
    J(iq,iq)=-Hinv*m.H{j};
end
end

function [L,R]=reconstruction(x,m)
% Density reconstruction Jacobians. Minmod is piecewise linear/homogeneous.
n=m.nr;I=speye(n);S=sparse(n,n);
if m.transport_order==2
    h=diff(m.r_cm);g=diff(x)./h;
    for i=2:n-1
        a=g(i-1);b=g(i);
        if sign(a)*sign(b)>0
            if abs(a)<abs(b),wa=1;wb=0;
            elseif abs(a)>abs(b),wa=0;wb=1;
            else,wa=.5;wb=.5;
            end
            S(i,i-1)=-wa/h(i-1);
            S(i,i)=wa/h(i-1)-wb/h(i);
            S(i,i+1)=wb/h(i);
        end
    end
end
L=I(1:n-1,:)+spdiags(m.r_edges_cm(2:n)-m.r_cm(1:n-1),0,n-1,n-1)*S(1:n-1,:);
R=I(2:n,:)-spdiags(m.r_cm(2:n)-m.r_edges_cm(2:n),0,n-1,n-1)*S(2:n,:);
end

function [di,da,dm]=rate_derivatives(e,c,mode)
% Derivatives of alpha*v_e, eta*v_e, alpha_m*v_e, per physical E [V/cm].
% Constants/branches below intentionally mirror air_coefficients and its
% nonnegative TWO-BODY attachment extension; all original thresholds retained.
N=2.45e19;en=e/N;B=ones(size(e))*5.593e-15;B(en>1.5e-15)=7.248e-15;
dalpha=c.alpha_cm1.*B./(en.^2*N);
di=dalpha.*c.speed_e_cm_s+c.alpha_cm1*c.mu_e_cm2_Vs;
s=ones(size(e))*6.089e-4;offset=ones(size(e))*(-2.893e-19);
hi=en>1.05e-15;s(hi)=8.889e-5;offset(hi)=2.567e-19;
two=s.*en+offset;three=N^2*4.7778e-59*en.^(-1.2749);
deta=s.*(two>0)-1.2749*three./e;
da=deta.*c.speed_e_cm_s+c.eta_cm1*c.mu_e_cm2_Vs;
switch mode
    case 'td_reconstruction',x=en/1e-17;bound=[2,20,45,200,600];dx=1/(N*1e-17);
    case 'literal_print',x=en;bound=[.02,.2,.45,2,6]*1e-19;dx=1/N;
    otherwise,error('Unsupported unchanged A8 mode: %s',mode);
end
p=zeros(size(e));
i=x>bound(4)&x<=bound(5);p(i)=-9.56211e-21;
i=x>bound(3)&x<=bound(4);p(i)=1.59660e-19-2*4.5072e-22*x(i);
i=x>bound(2)&x<=bound(3);p(i)=-6.5209e-20+2*1.009e-21*x(i);
i=x>bound(1)&x<=bound(2);p(i)=3.16824e-19-2*1.13913e-20*x(i);
dm=(N*dx*p).*c.speed_e_cm_s+c.alpha_m_cm1*c.mu_e_cm2_Vs;
end
