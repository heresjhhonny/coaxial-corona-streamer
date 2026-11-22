function model=build_radial_model(nr,geometry)
% Radial reduction of an infinitely long cylindrical discharge (cm, us).
% The operator is 1/r*d_r(r*d_r), not the spherical radial Laplacian.
root=fileparts(fileparts(mfilename('fullpath')));
addpath(root,fullfile(root,'coaxial2016'));
if nargin<2,geometry=struct('a_cm',.01,'b_cm',2.2,'first_cell_cm',.0001);end
a=geometry.a_cm;b=geometry.b_cm;first=geometry.first_cell_cm;
assert(a>0 && b>a && first>0 && first<(b-a)/nr);
grading=fzero(@(k) (b-a)*expm1(k/nr)/expm1(k)-first,[1e-6,30]);
re=a+(b-a)*expm1(grading*(0:nr)'/nr)/expm1(grading);
rc=(re(1:end-1)+re(2:end))/2;vol=diff(re.^2)/2;
d=diff(rc);g=re(2:end-1)./d;
K=sparse(nr,nr);
for i=1:nr-1
    K(i,i)=K(i,i)+g(i);K(i,i+1)=K(i,i+1)-g(i);
    K(i+1,i)=K(i+1,i)-g(i);K(i+1,i+1)=K(i+1,i+1)+g(i);
end
gin=a/(rc(1)-a);gout=b/(b-rc(end));
KP=K;KP(1,1)=KP(1,1)+gin;KP(end,end)=KP(end,end)+gout;
bc=zeros(nr,1);bc(1)=gin;
A=[2e-4,.005,1];lambda=[.055,.15,1];po2=760/5;
KH=cell(1,3);h=struct;
for j=1:3
    k=lambda(j)*po2;
    % Exact free-space radial DtN, applied through the half boundary cell.
    hin=k*besseli(1,k*a,1)/besseli(0,k*a,1);
    hout=k*besselk(1,k*b,1)/besselk(0,k*b,1);
    H=K+spdiags(k^2*vol,0,nr,nr);
    H(1,1)=H(1,1)+a*hin/(1+(rc(1)-a)*hin);
    H(end,end)=H(end,end)+b*hout/(1+(b-rc(end))*hout);
    KH{j}=H;
    h.inner(j)=hin;h.outer(j)=hout;
end
model=struct('nr',nr,'r_edges_cm',re,'r_cm',rc,'volume_cm2_per_rad',vol, ...
    'K',KP,'bc',bc,'H',{KH},'H_robin',h,'Apo22',A*po2^2, ...
    'voltage_scale',25000,'density_scale',1e10,'time_scale_s',1e-6, ...
    'e',1.6e-19,'eps0',8.85e-14,'photo_yield',.06*.038, ...
    'mu',[3.1e5/760,1800/760,1800/760],'A8_mode','td_reconstruction', ...
    'transport_order',2,'r1_cm',a,'r2_cm',b);
model.attachment_extension='nonnegative_two_body_fit';
model.Mass=spdiags([ones(4*nr,1);zeros(4*nr,1);1],0,8*nr+1,8*nr+1);
near=spdiags(ones(nr,5),-2:2,nr,nr);
J=kron(sparse(ones(8)),near);J(end+1,end+1)=0;
% Charge-outflow integral depends only on the boundary cells and potentials.
for c=1:5
    J(end,(c-1)*nr+[1,2,nr-1,nr])=1;
end
model.JPattern=spones(J);
end
