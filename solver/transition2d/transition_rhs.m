function [rhs,info,fields]=transition_rhs(t_s,n,mesh,ctx,cfg)
% All rates in seconds, cm, V, densities/cm^3; full-cylinder current in A/m.
assert(all(isfinite(n(:))) && min(n(:))>=0,'Negative/nonfinite stage density.');
nr=mesh.nr; nt=mesh.ntheta; ne=n(:,:,1); charge=n(:,:,2)-ne-n(:,:,3);
voltage=cfg.V0_V+cfg.ramp_kV_us*1e9*t_s;
[phi,Efaces,field_info]=fields2d_poisson(ctx,cfg.e_C/cfg.epsilon_F_cm*charge,voltage,0);
Er=field_info.Er_cell; Et=field_info.Etheta_cell; E=sqrt(Er.^2+Et.^2);
c=rebuild_reaction_coefficients(max(E(:),1e-12),cfg.A8_mode);
assert(all(c.alpha_m_cm1>=0) && all(c.eta_cm1>=0),'Negative empirical reaction coefficient.');
ion=reshape(c.alpha_cm1.*c.speed_e_cm_s,nr,nt).*ne;
[photo,photo_info]=fields2d_photo(ctx,cfg.photo_yield*ion);
assert(all(isfinite(photo(:))) && min(photo(:))>=0,'Invalid photoionization; no clipping is allowed.');
spot=zeros(nr,nt);
if cfg.spot_enabled
    x=mesh.r_centers_cm*cos(mesh.theta_centers_rad);
    y=mesh.r_centers_cm*sin(mesh.theta_centers_rad);
    % Width is the exp(-distance^2/width^2) radius, not Gaussian sigma.
    spot=cfg.spot_source_cm3_s*exp(-((x-cfg.spot_center_cm(1)).^2+ ...
        (y-cfg.spot_center_cm(2)).^2)/cfg.spot_width_cm^2);
end
flat=reshape(n,nr*nt,4);
[reaction,terms]=reaction_rhs(flat,c,photo(:),spot(:));
mu=[c.mu_e_cm2_Vs c.mu_p_cm2_Vs c.mu_n_cm2_Vs];
[transport,boundary,transport_info]=polar_transport_rhs(mesh,n,Efaces,mu,struct('order',cfg.transport_order));
rhs=transport+reshape(reaction,nr,nt,4);
loss=[c.eta_cm1.*c.speed_e_cm_s+c.beta_ei*flat(:,2), ...
    c.beta_ei*flat(:,1)+c.beta_ii*flat(:,3), ...
    c.kd*flat(:,4)+c.beta_ii*flat(:,2), ...
    c.kd*flat(:,3)+c.kq*c.O2_cm3*ones(nr*nt,1)];
max_loss=max(loss(:));
max_rate=max([max_loss; c.alpha_cm1.*c.speed_e_cm_s; c.alpha_m_cm1.*c.speed_e_cm_s]);
inverse_transport=1/transport_info.dt_positivity_s;
dt_positive=1/(inverse_transport+max_loss);
conductivity=cfg.e_C*(mu(1)*flat(:,1)+mu(2)*flat(:,2)+mu(3)*flat(:,3));
dt_dielectric=cfg.dielectric_fraction*cfg.epsilon_F_cm/max(conductivity);
dt_reaction=cfg.reaction_fraction/max(max_rate,realmin);
dt_bound=min([cfg.safety*dt_positive,dt_dielectric,dt_reaction,cfg.max_dt_ns*1e-9]);
V=mesh.volume_cm2;
balance=reshape(sum(sum(rhs.*V,1),2),1,4)+boundary;
reaction_balance=sum(reaction(:,2)-reaction(:,1)-reaction(:,3));
number_rate=reshape(sum(sum(abs(rhs).*V,1),2),1,4);
charge_residual=dot([-1 1 -1 0],balance);
charge_scale=sum(number_rate(1:3))+sum(abs(boundary(1:3)))+realmin;
qsign=[-1 1 -1]; velocity=zeros(nr,nt,3);
for s=1:3, velocity(:,:,s)=qsign(s)*mu(s)*Er; end
components=zeros(1,3);
% Integral of the radial weighting field 1/(r*log(b/a)) over each polar cell.
weight=diff(mesh.r_edges_cm)*diff(mesh.theta_edges_rad)/log(mesh.r_edges_cm(end)/mesh.r_edges_cm(1));
for s=1:3
    components(s)=2*100*cfg.e_C*qsign(s)*sum(sum(weight.*n(:,:,s).*velocity(:,:,s)));
end
capacitance_F_m=2*pi*cfg.epsilon_F_cm*100/log(mesh.r_edges_cm(end)/mesh.r_edges_cm(1));
capacitive=capacitance_F_m*cfg.ramp_kV_us*1e9;
charge_C_m=2*100*cfg.e_C*sum(sum(charge.*V));
gauss_C_m=2*100*cfg.epsilon_F_cm*(sum(Efaces.Er(end,:).*mesh.radial_face_cm(end,:))- ...
    sum(Efaces.Er(1,:).*mesh.radial_face_cm(1,:)));
info=struct('time_ns',t_s*1e9,'voltage_V',voltage, ...
    'dt_bound_s',dt_bound,'dt_positive_s',dt_positive, ...
    'dt_reaction_s',dt_reaction,'dt_dielectric_s',dt_dielectric, ...
    'max_density_cm3',reshape(max(max(n,[],1),[],2),1,4), ...
    'min_density_cm3',reshape(min(min(n,[],1),[],2),1,4), ...
    'max_E_V_cm',max(E(:)),'max_photo_cm3_s',max(photo(:)), ...
    'max_detachment_cm3_s',max(terms.detachment), ...
    'particle_current_components_A_m',components,'particle_current_A_m',sum(components), ...
    'capacitance_F_m',capacitance_F_m,'capacitive_current_A_m',capacitive, ...
    'total_ramo_current_A_m',sum(components)+capacitive, ...
    'boundary_number_per_cm_s',boundary, ...
    'boundary_charge_current_A_m',2*100*cfg.e_C*dot([-1 1 -1 0],boundary), ...
    'inner_boundary_charge_current_A_m',2*100*cfg.e_C*dot([-1 1 -1 0],transport_info.boundary_inner), ...
    'outer_boundary_charge_current_A_m',2*100*cfg.e_C*dot([-1 1 -1 0],transport_info.boundary_outer), ...
    'charge_C_m',charge_C_m,'gauss_charge_C_m',gauss_C_m, ...
    'charge_rate_relative_residual',abs(charge_residual)/charge_scale, ...
    'reaction_charge_algebra_sum',reaction_balance);
assert(info.charge_rate_relative_residual<cfg.charge_relative_tolerance,'Charge-rate balance failed.');
assert(max(n(:))<=cfg.maximum_density_cm3,'Density exceeds neutral gas density guard.');
assert(info.max_E_V_cm<=cfg.maximum_E_V_cm,'Electric field exceeds declared guard.');
fields=struct('phi_V',phi,'Efaces',Efaces,'Er_V_cm',Er,'Etheta_V_cm',Et, ...
    'photo_cm3_s',photo,'spot_cm3_s',spot,'poisson_info',field_info,'photo_info',photo_info);
end
