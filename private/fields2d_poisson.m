function [phi,Efaces,info] = fields2d_poisson(ctx,rho_over_epsilon,Vinner,Vouter)
% -laplacian(phi)=rho/epsilon, inner/outer constant electrode potentials.
% rho_over_epsilon: nr-by-nt, V/cm^2. Returned E in V/cm.
if nargin<4,Vouter=0;end
assert(isequal(size(rho_over_epsilon),[ctx.nr,ctx.nt]) && all(isfinite(rho_over_epsilon),'all'));
assert(isscalar(Vinner) && isscalar(Vouter) && isfinite(Vinner) && isfinite(Vouter));
rhs=ctx.radial_weight_cm2.*fields2d_dct(ctx,rho_over_epsilon);
rhs(1,1)=rhs(1,1)+ctx.poisson_inner_conductance*Vinner*sqrt(ctx.nt);
rhs(end,1)=rhs(end,1)+ctx.poisson_outer_conductance*Vouter*sqrt(ctx.nt);
modal=fields2d_tridiagonal(ctx.poisson_factor,rhs);
phi=fields2d_dct(ctx,modal,true);
Er=zeros(ctx.nr+1,ctx.nt);Et=zeros(ctx.nr,ctx.nt+1);
Er(1,:)=(Vinner-phi(1,:))/(ctx.r_cm(1)-ctx.r_edges_cm(1));
Er(2:end-1,:)=(phi(1:end-1,:)-phi(2:end,:))./diff(ctx.r_cm);
Er(end,:)=(phi(end,:)-Vouter)/(ctx.r_edges_cm(end)-ctx.r_cm(end));
% Area-averaged angular-face field: integral(1/r dr)/Delta r. This makes
% Etheta*face_length exactly consistent with the electrostatic FV flux.
Et(:,2:end-1)=(phi(:,1:end-1)-phi(:,2:end))/ctx.dtheta ...
    .*ctx.angular_face_inverse_r_per_cm;
Efaces=struct('Er',Er,'Etheta',Et);
if nargout>2
    Ec=(Er(1:end-1,:)+Er(2:end,:))/2;
    Etc=(Et(:,1:end-1)+Et(:,2:end))/2 ...
        ./(ctx.r_cm.*ctx.angular_face_inverse_r_per_cm);
    qi=2*ctx.r_edges_cm(1)*sum(Er(1,:))*ctx.dtheta;
    qo=-2*ctx.r_edges_cm(end)*sum(Er(end,:))*ctx.dtheta;
    qg=2*sum(ctx.volume_cm2.*rho_over_epsilon,'all');
    info=struct('relative_linear_residual',fields2d_modal_residual(ctx.poisson_factor,modal,rhs), ...
        'Er_cell',Ec,'Etheta_cell',Etc,'E_magnitude',hypot(Ec,Etc), ...
        'Q_inner_over_epsilon',qi,'Q_outer_over_epsilon',qo,'Q_gas_over_epsilon',qg, ...
        'Q_inner_C_per_cm',qi*ctx.options.epsilon_F_per_cm, ...
        'Q_outer_C_per_cm',qo*ctx.options.epsilon_F_per_cm, ...
        'Q_gas_C_per_cm',qg*ctx.options.epsilon_F_per_cm, ...
        'charge_balance_relative_error',abs(qi+qo+qg)/(abs(qi)+abs(qo)+abs(qg)+realmin), ...
        'charge_scope','Full circular cross section, per cm of cylinder axial length');
end
end
