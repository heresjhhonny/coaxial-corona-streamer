function [mesh,density,background,cfg]=load_radial_background(path,cfg)
contents=whos('-file',path); available={contents.name};
wanted=intersect({'sol','m','last_y','last_t','background_assessment','source_selection'},available);
data=load(path,wanted{:});
assert(isfield(data,'m'),'Radial checkpoint must contain m.');
m=data.m; nr=m.nr;
assert(isfield(m,'density_scale'),'Invalid radial checkpoint scale.');
if isfield(data,'sol')
    sol=data.sol;
    assert(size(sol.y,1)>=4*nr,'Invalid radial solution state.');
    if isempty(cfg.background_time_us)
        k=numel(sol.x);
    else
        [distance,k]=min(abs(sol.x-cfg.background_time_us));
        assert(distance<=max(1e-10,abs(cfg.background_time_us)*1e-8), ...
            'Requested time is not stored; prepare a time-specific checkpoint explicitly.');
    end
    source_time=sol.x(k); state=sol.y(:,k); source_format='sol';
else
    assert(isfield(data,'last_y') && isfield(data,'last_t'), ...
        'Expected sol or last_y/last_t in the radial checkpoint.');
    state=data.last_y(:); source_time=data.last_t; k=1;
    assert(numel(state)>=4*nr && isscalar(source_time) && isfinite(source_time),'Invalid single-state checkpoint.');
    if ~isempty(cfg.background_time_us)
        assert(abs(source_time-cfg.background_time_us)<=max(1e-10,abs(cfg.background_time_us)*1e-8), ...
            'Requested time differs from the stored last_t.');
    end
    source_format='last_y_last_t';
end
radial=reshape(state(1:4*nr),nr,4)*m.density_scale;
assert(all(isfinite(radial(:))) && min(radial(:))>=0, ...
    'Radial checkpoint contains negative/nonfinite density; it cannot be silently clipped.');
mesh=polar_transport_mesh(m.r_edges_cm,linspace(0,pi,cfg.ntheta+1));
density=repmat(reshape(radial,nr,1,4),1,cfg.ntheta,1);
if isfield(m,'e'), cfg.e_C=m.e; end
if isfield(m,'eps0'), cfg.epsilon_F_cm=m.eps0; end
assert(strcmp(m.A8_mode,cfg.A8_mode),'A8 mode differs from the background.');
qualified=cfg.background_qualified; assessment=struct();
if isfield(data,'background_assessment')
    assessment=data.background_assessment;
    assert(isstruct(assessment) && isfield(assessment,'stable') && ...
        isscalar(assessment.stable) && ismember(assessment.stable,[false true]), ...
        'background_assessment.stable must be a scalar Boolean.');
    qualified=qualified && logical(assessment.stable);
end
background=struct('source_path',path,'source_time_us',source_time, ...
    'source_format',source_format, ...
    'source_index',k,'density_scale_cm3',m.density_scale, ...
    'qualified',qualified,'qualification_requested',cfg.background_qualified, ...
    'assessment',assessment,'label',cfg.background_label, ...
    'radial_mapping','Replicated conserved radial cell averages into each theta cell', ...
    'negative_density_clipping',false);
% Metadata only: the complete radial state/ledger remains in the frozen source.
% The four species map above is unchanged; the 2D charge budget is a new local budget.
background.radial_provenance=struct('checkpoint_path',path,'source_time_us',source_time, ...
    'radial_state_entries',numel(state),'raw_radial_boundary_integral_normalized',state(end), ...
    'full_radial_ledger_location','Frozen source MAT: projection_ledger, point_origin and original last_y', ...
    'two_dimensional_budget','New local initial_number and zero cumulative boundary; radial history is provenance, not an exact time-integrator restart');
if isfield(data,'source_selection')
    provenance=data.source_selection;
    keep={'source_path','source_column_matlab','source_time_us','current_A_m','full_state_entries', ...
          'source_sha256','source_solution_sha256','source_state_sha256','state_sha256', ...
          'physical_boundary_charge_C_m','projection_charge_C_m','global_reference_C_m','corrected_charge_defect_C_m', ...
          'raw_classifier_qualified','user_accepted_background'};
    for j=1:numel(keep)
        if isfield(provenance,keep{j}),background.radial_provenance.(keep{j})=provenance.(keep{j});end
    end
end
end
