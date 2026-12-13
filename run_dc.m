function result = run_dc(state, duration_us)
%RUN_DC Integrate one radial DC interval. Duration is in microseconds.
%   run_dc('14kV_start',1e-4)      % Gaussian electron and ion seed
%   run_dc('8kV_endpoint',0.01)    % continue a saved DC state
if nargin < 1, state = '14kV_start'; end
if nargin < 2, duration_us = 1e-4; end
validateattributes(duration_us,{'numeric'},{'scalar','real','positive','finite'});
states = {'14kV_start','8kV_endpoint','11kV_endpoint','14kV_peak','14kV_valley'};
bias = [14 8 11 14 14];
k = find(strcmp(state,states));
assert(isscalar(k),'Unknown DC initial state.');
m = build_radial_model(240);
run = struct('V0',1000*bias(k),'ramp_kV_us',0,'ramp_start_us',0);
if k==1
    t0 = 0;
    y = radial_initial(m,run.V0);
    ledger = struct('initial_charge_invariant_normalized',0);
    [y,ledger] = project_iv_state(t0,y,m,run,ledger);
else
    root = fileparts(mfilename('fullpath'));
    s = load(fullfile(root,'initial_states',[states{k} '.mat']));
    assert(s.m.nr==m.nr && s.m.density_scale==m.density_scale && ...
        max(abs(s.m.r_edges_cm(:)-m.r_edges_cm(:)))<1e-12,'Inconsistent radial grid.');
    t0 = s.last_t;
    y = s.last_y(:);
    scale = m.e*m.density_scale*100;
    ledger = struct('initial_charge_invariant_normalized',s.global_reference_C_m/scale, ...
        'cumulative_projection_charge_C_m',s.projection_charge_C_m, ...
        'cumulative_projection_charge_normalized',s.projection_charge_C_m/scale);
end
tol = struct('RelTol',2e-4,'DensityAbsTol_cm3',1e-3,'ElectronAbsTol_cm3',1e-6, ...
    'PhotoAbsTol_normalized',1e-13,'MaxStep_us',0.02);
opts = struct('projection_ledger',ledger,'initial_projection_done',true, ...
    'potential_coordinates','space_charge','consistent_initialization',k~=1, ...
    'max_pieces',100000,'max_projection_events',100000,'keep_solver_pieces',false);
result = integrate_projected_iv(m,run,y,t0,t0+duration_us,tol,opts);
assert(result.completed,'DC integration stopped at %.12g us (%s).', ...
    result.last_t_us,result.stop_reason);
[~,result.diagnostics] = radial_rhs(result.last_t_us,result.last_y,m,run);
result.r_edges_cm = m.r_edges_cm;
result.density_cm3 = reshape(result.last_y(1:4*m.nr),m.nr,4)*m.density_scale;
end
