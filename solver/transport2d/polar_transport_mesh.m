function mesh = polar_transport_mesh(r_edges_cm, theta_edges_rad)
%POLAR_TRANSPORT_MESH Conservative Cartesian cross-section in polar cells.
% Volumes are areas [cm^2] per unit axial length, NOT axisymmetric r-z volumes.
% A density [cm^-3] times volume is a particle count per axial cm [cm^-1].
r = r_edges_cm(:); t = theta_edges_rad(:)';
assert(numel(r)>=3 && numel(t)>=3,'At least two cells in each direction.');
assert(all(isfinite(r)) && all(isfinite(t)) && r(1)>0, 'Invalid edges.');
assert(all(diff(r)>0) && all(diff(t)>0),'Edges must increase strictly.');
mesh.r_edges_cm = r;
mesh.theta_edges_rad = t;
mesh.nr = numel(r)-1; mesh.ntheta = numel(t)-1;
% Radial volume centroids for the r dr dtheta measure.
mesh.r_centers_cm = (2/3)*(r(2:end).^3-r(1:end-1).^3)./(r(2:end).^2-r(1:end-1).^2);
mesh.theta_centers_rad = (t(1:end-1)+t(2:end))/2;
mesh.volume_cm2 = 0.5*diff(r.^2)*diff(t);
mesh.radial_face_cm = r*diff(t);
mesh.theta_face_cm = diff(r)*ones(1,numel(t));
mesh.geometry = 'Cartesian half-annulus per unit cylinder axial length';
end
