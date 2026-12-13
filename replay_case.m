function result = replay_case(id, mode, output_dir, stop_ns)
%REPLAY_CASE Start a voltage ramp from a radial DC state.
%   ids = replay_case();
%   replay_case('14kV_valley_050ns')                 % check the initial field
%   replay_case('14kV_valley_050ns','run','out')     % full ramp
%   replay_case('14kV_valley_050ns','run','test',0.004)
states = {'8kV_endpoint','11kV_endpoint','14kV_peak','14kV_valley'};
bias = [8 11 14 14];
% Twelve reference ramps followed by the two weak-source controls.
state_index = [repelem(1:4,3) 3 4];
duration = [repmat([50 100 200],1,4) 50 50];
weak_source = [false(1,12) true true];
ids = cell(numel(duration),1);
for k = 1:numel(ids)
    ids{k} = sprintf('%s_%03dns',states{state_index(k)},duration(k));
    if weak_source(k), ids{k} = [ids{k} '_weak']; end
end
if nargin == 0
    result = ids;
    return
end
if nargin < 2, mode = 'check'; end
mode = validatestring(mode,{'check','run'});
k = find(strcmp(ids,id));
assert(isscalar(k),'Use replay_case() to list the case IDs.');
weak = weak_source(k);
i = state_index(k);
T = duration(k);
root = fileparts(mfilename('fullpath'));
s = load(fullfile(root,'initial_states',[states{i} '.mat']));
cfg = ramp_settings(s,bias(i),T,weak);
mesh = polar_transport_mesh(s.m.r_edges_cm,linspace(0,pi,cfg.ntheta+1));
radial = reshape(s.last_y(1:4*s.m.nr),s.m.nr,4)*s.m.density_scale;
n = repmat(reshape(radial,s.m.nr,1,4),1,cfg.ntheta,1);
assert(isequal(size(n),[240 200 4]) && all(isfinite(n(:))) && min(n(:))>=0);
ctx = fields2d_initialize(mesh.r_edges_cm,mesh.theta_edges_rad, ...
    struct('epsilon_F_per_cm',cfg.epsilon_F_cm));
if strcmp(mode,'check')
    [rhs,info,fields] = transition_rhs(0,n,mesh,ctx,cfg);
    assert(all(isfinite(rhs(:))) && info.voltage_V==cfg.V0_V);
    err = check_initial(i,weak,info,fields);
    result = struct('id',id,'t_ns',0,'radial_cells',mesh.nr, ...
        'angular_cells',mesh.ntheta,'max_relative_error',err);
    return
end
assert(nargin>=3 && strlength(string(output_dir))>0,'Specify a new output directory.');
if nargin==4
    validateattributes(stop_ns,{'numeric'},{'scalar','real','finite','positive','<=',T});
    cfg.end_time_ns = double(stop_ns);
end
background = struct('state',states{i},'source_time_us',s.last_t,'qualified',s.stable);
result = run_transition2d(n,mesh,ctx,cfg,background,output_dir);
end

function cfg = ramp_settings(s,V,T,weak)
cfg.ntheta = 200;
cfg.V0_V = V*1000;
cfg.end_time_ns = T;
cfg.ramp_kV_us = 10000/T;
cfg.background_time_us = s.last_t;
cfg.A8_mode = s.m.A8_mode;
cfg.e_C = s.m.e;
cfg.epsilon_F_cm = s.m.eps0;
cfg.spot_enabled = true;
cfg.spot_center_cm = [0.025;0.025];
cfg.spot_width_cm = 0.0025;
cfg.spot_source_cm3_s = 2.5e16;
if weak, cfg.spot_source_cm3_s = 2.5e12; end
cfg.photo_yield = 0.00228;
cfg.transport_order = 2;
cfg.safety = 0.8;
cfg.reaction_fraction = 0.15;
cfg.dielectric_fraction = 0.25;
cfg.RelTol = 0.002;
cfg.AbsTol_cm3 = 1;
cfg.max_dt_ns = 0.05;
cfg.min_dt_s = 1e-20;
cfg.initial_dt_s = 1e-13;
cfg.max_steps = 2000000;
cfg.max_rejects = 30;
cfg.maximum_density_cm3 = 2.45e19;
cfg.maximum_E_V_cm = 2e6;
cfg.charge_relative_tolerance = 1e-9;
cfg.max_wall_s = 43200;
end

function err = check_initial(i,weak,info,fields)
% Saved maxima of E (V/cm) and the four species densities (cm^-3).
reference = [ ...
    118664.75301356454 6270563.7604315765 1097311070.0388854 19047821.982256517 167725916152764.9
    118561.73033647831 28212921.81447963 4928297859.360967 85770537.61108305 760526927900260.9
    116690.01563046183 412959756.4586104 95282111558.98112 1353703836.75952 647491915040743.0
    119553.76361016704 5402790.092832732 42893726747.25886 15311779.998531125 647634124356237.6];
source = [2.466865030430152e16 2.466865030430152e12];
expected = [reference(i,:) source(1+weak)];
actual = [info.max_E_V_cm info.max_density_cm3(:)' max(fields.spot_cm3_s(:))];
err = max(abs(actual-expected)./max(1,abs(expected)));
assert(err<1e-8,'Initial field, densities or source differ from the reference.');
end
