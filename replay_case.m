function result = replay_case(case_id, mode, output_dir)
%REPLAY_CASE List, check, or run one archived positive-corona voltage ramp.
% No arguments lists case IDs. The default mode for one ID is 'check'.
% 'run' requires the caller to supply a new output directory.
root = fileparts(mfilename('fullpath'));
cases = jsondecode(fileread(fullfile(root, 'cases.json')));
if nargin == 0
    result = {cases.id}';
    return
end
if nargin < 2
    mode = 'check';
end
mode = validatestring(mode, {'check', 'run'});
index = find(strcmp({cases.id}, case_id));
assert(isscalar(index), 'Unknown case ID. Call replay_case() for available IDs.');
case_data = cases(index);
if strcmp(mode, 'run')
    assert(nargin == 3 && ~isempty(output_dir), 'Specify a new output directory.');
    assert(~isfile(output_dir) && ~isfolder(output_dir), 'Output already exists.');
end

code = fullfile(root, 'solver');
prior_path = path;
restore_path = onCleanup(@() path(prior_path));
addpath(code, fullfile(code, 'transition2d'), fullfile(code, 'transport2d'), ...
    fullfile(code, 'fields2d'), fullfile(code, 'coaxial2016'));
assert(strcmp(which('run_transition2d'), fullfile(code, 'transition2d', 'run_transition2d.m')));
cfg = jsondecode(fileread(fullfile(root, case_data.configuration)));
donor = fullfile(root, case_data.donor);
if strcmp(mode, 'run')
    result = run_transition2d(donor, output_dir, cfg);
    assert(result.completed && strcmp(result.stop_reason,'endpoint') && ...
        abs(result.time_ns - case_data.duration_ns) < 1e-7, 'Ramp did not reach its endpoint.');
    return
end

[mesh,n,background,cfg] = load_radial_background(donor, transition_defaults(cfg));
assert(isequal(size(n), [240 200 4]) && ...
    abs(background.source_time_us-cfg.background_time_us) < 1e-7);
ctx = fields2d_initialize(mesh.r_edges_cm, mesh.theta_edges_rad, ...
    struct('epsilon_F_per_cm', cfg.epsilon_F_cm));
[rhs,info,fields] = transition_rhs(0,n,mesh,ctx,cfg);
assert(all(isfinite(rhs(:))) && info.voltage_V == cfg.V0_V);
expected = [case_data.initial_max_E_V_cm; case_data.initial_max_n_cm3(:); ...
    case_data.initial_spot_max_cm3_s];
actual = [info.max_E_V_cm; info.max_density_cm3(:); max(fields.spot_cm3_s(:))];
relative_error = max(abs(actual - expected) ./ max(1, abs(expected)));
assert(relative_error < 1e-8, 'Initial values differ from the archived first field frame.');
result = struct('id',case_data.id,'t_ns',0,'radial_cells',mesh.nr, ...
    'angular_cells',mesh.ntheta,'max_relative_error',relative_error);
end
