function [dy,diag]=radial_rhs(t,y,m,run)
n=m.nr;d=reshape(y(1:4*n),n,4);phi=y(4*n+1:5*n);
q=reshape(y(5*n+1:8*n),n,3);
V=run.V0+run.ramp_kV_us*1000*max(t-run.ramp_start_us,0);
E=radial_field(m,phi,V/m.voltage_scale);
c=rebuild_reaction_coefficients(max(abs(E.cell),1e-12),m.A8_mode);
[R,terms]=reaction_rhs(d*m.density_scale,c,sum(q,2)*m.density_scale/m.time_scale_s,zeros(n,1));
[T,out]=radial_transport(m,d,E.face);
dd=R*m.time_scale_s/m.density_scale+T;
charge=d(:,2)-d(:,1)-d(:,3);
resphi=m.bc*(V/m.voltage_scale)+m.volume_cm2_per_rad* ...
    (m.e/m.eps0*m.density_scale/m.voltage_scale).*charge-m.K*phi;
resphi=resphi./diag_sparse(m.K);
I=m.photo_yield*m.time_scale_s*c.alpha_cm1.*c.speed_e_cm_s.*d(:,1);
resq=zeros(n,3);
for j=1:3
    resq(:,j)=(m.Apo22(j)*m.volume_cm2_per_rad.*I-m.H{j}*q(:,j))./diag_sparse(m.H{j});
end
dy=[dd(:);resphi;resq(:);out(2)-out(1)-out(3)];
if nargout>1
    % Ramo-Shockley conduction current per unit length; excludes C*dV/dt.
    drift=[-m.mu(1)*E.cell,m.mu(2)*E.cell,-m.mu(3)*E.cell];
    particle_current=d(:,1:3).*drift.*[-1,1,-1]*m.density_scale;
    components=m.e*2*pi/log(m.r2_cm/m.r1_cm)* ...
        sum(m.volume_cm2_per_rad.*particle_current./m.r_cm,1)*100;
    diag=struct('voltage_V',V,'current_components_A_m',components, ...
        'current_A_m',sum(components),'min_density_cm3',min(d,[],1)*m.density_scale, ...
        'max_density_cm3',max(d,[],1)*m.density_scale, ...
        'max_E_V_cm',max(abs(E.cell)), ...
        'charge_balance_normalized',2*pi*sum(m.volume_cm2_per_rad.*charge)+y(end), ...
        'net_charge_C_m',m.e*m.density_scale*2*pi*sum(m.volume_cm2_per_rad.*charge)*100, ...
        'max_photo_cm3_s',max(sum(q,2))*m.density_scale/m.time_scale_s, ...
        'max_detachment_cm3_s',max(terms.detachment));
end
end
function d=diag_sparse(A)
d=full(diag(A));
end
