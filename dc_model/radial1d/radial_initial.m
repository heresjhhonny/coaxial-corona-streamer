function y=radial_initial(m,V0_V)
if nargin<2,V0_V=m.voltage_scale;end
vnorm=V0_V/m.voltage_scale;
n=m.nr;d=zeros(n,4);
d(:,1)=1e4*exp(-((m.r_cm-(m.r1_cm+.01))/.02).^2)/m.density_scale;
d(:,2)=d(:,1);
phi=(m.K\m.bc)*vnorm;
E=radial_field(m,phi,vnorm);
c=rebuild_reaction_coefficients(max(abs(E.cell),1e-12),m.A8_mode);
I=m.photo_yield*m.time_scale_s*c.alpha_cm1.*c.speed_e_cm_s.*d(:,1);
q=zeros(n,3);
for j=1:3,q(:,j)=m.H{j}\(m.Apo22(j)*m.volume_cm2_per_rad.*I);end
y=[d(:);phi;q(:);0];
end
