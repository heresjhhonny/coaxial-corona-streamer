function [rhs,outward]=radial_transport(m,d,Eface)
% MUSCL/minmod conservative drift; particles absorbed at outflow electrodes.
% Densities are normalized, velocity cm/us. No artificial density clipping.
n=m.nr;v=Eface*(m.mu.*[-1,1,-1])*m.time_scale_s;
left=d(1:end-1,1:3);right=d(2:end,1:3);
if m.transport_order==2
    grad=diff(d(:,1:3),1,1)./diff(m.r_cm);slope=zeros(n,3);
    slope(2:end-1,:)=minmod(grad(1:end-1,:),grad(2:end,:));
    left=left+slope(1:end-1,:).*(m.r_edges_cm(2:end-1)-m.r_cm(1:end-1));
    right=right-slope(2:end,:).*(m.r_cm(2:end)-m.r_edges_cm(2:end-1));
end
flux=zeros(n+1,3);
flux(2:end-1,:)=max(v(2:end-1,:),0).*left+min(v(2:end-1,:),0).*right;
flux(1,:)=min(v(1,:),0).*d(1,1:3);
flux(end,:)=max(v(end,:),0).*d(end,1:3);
weighted=m.r_edges_cm.*flux;
rhs=zeros(n,4);rhs(:,1:3)=-diff(weighted,1,1)./m.volume_cm2_per_rad;
outward=2*pi*(weighted(end,:)-weighted(1,:));
end
function a=minmod(x,y)
a=.5*(sign(x)+sign(y)).*min(abs(x),abs(y));
end
