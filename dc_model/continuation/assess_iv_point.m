function [report,diagnostics] = assess_iv_point(segment_dirs,options)
%ASSESS_IV_POINT Read-only I-V assessment of saved radial DC segments.
% [report,diagnostics]=assess_iv_point({segment1,segment2,...},options)
% This assessor performs no integration, clipping, interpolation or field solve.
% The producing integrator DOES project accepted negative densities. Every
% saved field must carry its signed cumulative projection charge separately;
% y(end) remains the actual physical boundary charge, never a compensated one.
% sol.x is in us; sol.y contains ordinary n/nscale, phi/Vscale, photo states,
% and the original cumulative charge-outflow variable. Input may contain all
% segments; start with four and, when cycle evidence needs more history,
% inspect progressively more existing segments (bounded by 30 by default).
% All retained saved states are checked, including those not selected for RHS
% diagnostics. Mean currents use physical-time trapezoidal integration.

if nargin<2,options=struct();end
o=defaults(options);
if ischar(segment_dirs) || (isstring(segment_dirs) && isscalar(segment_dirs))
    segment_dirs={char(segment_dirs)};
elseif isstring(segment_dirs)
    segment_dirs=cellstr(segment_dirs);
end
assert(iscell(segment_dirs) && ~isempty(segment_dirs),'Provide chronological saved segment directories.');
all_paths=reshape(segment_dirs,1,[]);
limit=min(numel(all_paths),o.maximum_history_segments);
count=min(limit,o.history_window_count);attempted=[];
while true
    attempt=o;attempt.history_window_count=max(o.required_windows+1,count);
    [report,diagnostics]=assess_saved_history(all_paths(end-count+1:end),attempt);
    attempted(end+1)=count; %#ok<AGROW>
    fatal=ismember(report.state_kind,{'unqualified_numerical_samples', ...
        'unqualified_charge_or_gauss_integrity','unqualified_current_sampling_resolution'});
    % A stationary/extinct result does not need an invented period. A
    % numerically invalid recent tail cannot be repaired by reading older data.
    need_more=~report.qualified && report.minimum_age_satisfied && ~fatal && ...
        report.cycle.complete_cycles_detected<o.minimum_complete_cycles;
    if ~o.adaptive_cycle_history || ~need_more || count>=limit,break;end
    count=min(limit,max(count+1,2*count));
end
report.input_segment_count=numel(all_paths);
report.history_expansion=struct('enabled',o.adaptive_cycle_history, ...
    'attempted_segment_counts',attempted,'maximum_segments',o.maximum_history_segments, ...
    'available_segments',numel(all_paths),'read_only_existing_saved_states',true, ...
    'limit_reached',count>=limit,'cycle_required_complete_count',o.minimum_complete_cycles);
if ~report.qualified && strcmp(report.state_kind,'unqualified_developing') && ...
        report.cycle.visible_oscillation && report.cycle.complete_cycles_detected<o.minimum_complete_cycles
    report.state_kind='unqualified_insufficient_cycle_history';
    report.reason='The existing finite saved history does not contain three complete resolved recent cycles; this is not a conclusion that periodic corona is impossible.';
end
end

function [report,diagnostics]=assess_saved_history(all_paths,o)
paths=all_paths(max(1,numel(all_paths)-o.history_window_count+1):end);
meta=cell(size(paths));m=[];run=[];point_origin=[];
for j=1:numel(paths)
    paths{j}=char(paths{j});file=fullfile(paths{j},'solution.mat');
    assert(isfile(file),'Saved solution is missing: %s',file);
    S=load(file,'m','run','point_origin');
    assert(isfield(S,'m') && isfield(S,'run'),'Missing model/voltage metadata.');
    assert(isfield(S,'point_origin'),'Serial point solution lacks point-age/charge provenance.');
    if isempty(m),m=S.m;run=S.run;point_origin=S.point_origin;else
        assert_same_model(m,S.m);assert(isequaln(run,S.run),'Segments have different voltage programs.');
        assert(isequaln(point_origin,S.point_origin),'Segments have different point origins.');
    end
    meta{j}=solution_info(file,m.nr,o.require_projection_ledger);
end
projection_enabled=all(cellfun(@(z)z.has_projection_ledger,meta));
assert(projection_enabled || ~any(cellfun(@(z)z.has_projection_ledger,meta)), ...
    'IVAssessment:MixedProjectionHistory','Cannot mix projected and unprojected segment histories.');
if o.require_projection_ledger
    assert(isfield(point_origin,'negative_density_projection') && ...
        isequal(point_origin.negative_density_projection,true), ...
        'IVAssessment:MissingProjectionDeclaration', ...
        'Projected history must explicitly declare point_origin.negative_density_projection=true.');
end
% Derive assessment references from the complete point's recorded origin.
% The cumulative invariant reference is inherited from the FIRST scan seed;
% it is never reset to the new point's net gas charge or its current defect.
assert(point_origin.point_age_start_us==0,'Each voltage point must have local age zero.');
o.initial_time_us=point_origin.point_age_start_us;
o.initial_charge_invariant_normalized=point_origin.initial_charge_invariant_normalized;
o.point_start_charge_invariant_normalized=point_origin.point_start_charge_invariant_normalized;
o.initial_net_charge_C_m=point_origin.initial_net_charge_C_m;
o.scan_elapsed_start_us=point_origin.scan_elapsed_start_us;
assert(run.ramp_kV_us==0 && run.V0>0,'Only one fixed positive DC voltage may be assessed.');
assert(abs(m.r1_cm-o.expected_r1_cm)<=1e-12 && abs(m.r2_cm-o.expected_r2_cm)<=1e-12, ...
    'Saved geometry differs from the declared I-V experiment.');
if ~isempty(o.expected_voltage_V)
    assert(abs(run.V0-o.expected_voltage_V)<=1e-8,'Saved voltage differs from the requested point.');
end
assert(m.nr>=4 && numel(m.volume_cm2_per_rad)==m.nr && all(m.volume_cm2_per_rad>0));
finish=meta{end}.time_us(end);n=m.nr;w=m.volume_cm2_per_rad(:);
transit=1e6*(m.r2_cm^2-m.r1_cm^2)*log(m.r2_cm/m.r1_cm)/(2*m.mu(2)*run.V0);
minimum_age=max(o.required_windows*o.window_us,o.required_ion_transits*transit);
minimum_age=max(minimum_age,o.minimum_age_us);
analysis_start=finish-o.required_windows*o.window_us;
% Segment lengths need not equal the stationary assessment window. Preserve
% all actual states in the selected bounded segment prefix for long cycles.
history_start=max(o.initial_time_us,meta{1}.time_us(1));

% Select actual stored samples. The selection interval is a diagnostic
% resolution, not an ode15s accepted step. Preserve each segment endpoint.
indices=cell(size(paths));capacity=0;
for j=1:numel(paths)
    x=meta{j}.time_us;
    in=find(x>=history_start-1e-9 & x<=finish+1e-9);
    assert(~isempty(in),'Retained segment has no overlap with the assessment history.');
    bins=floor((x(in)-history_start)/o.sample_interval_us+1e-7);
    ix=in(unique([1,find(diff(bins)>0)+1,numel(in)]));
    if j>1,ix=ix(x(ix)>meta{j-1}.time_us(end)+1e-10);end
    indices{j}=ix;capacity=capacity+numel(ix);
end
T=nan(1,capacity);I=nan(1,capacity);components=nan(capacity,3);
Q=nan(1,capacity);Emax=nan(1,capacity);impact=nan(1,capacity);
E=nan(n,capacity);density=nan(n,4,capacity);gauss=nan(1,capacity);
invariant=nan(1,capacity);source_id=zeros(1,capacity);source_column=zeros(1,capacity);
sample_admissible=false(1,capacity);sample_nonnegative=false(1,capacity);
rawT=[];rawMin=zeros(0,4);rawFinite=false(0,1);rawNegCount=zeros(0,4);
rawGauss=[];rawGaussParticle=[];rawGaussDefectC=[];rawBudgetRatio=[];rawBudgetDefectC=[];rawBudgetAllowedC=[];rawLocalBudgetDefectC=[];
rawUncorrectedBudgetDefectC=[];rawProjectionChargeC=[];projection=nan(1,capacity);
seams=struct([]);used=0;previous_last=[];previous_t=[];previous_projection=[];
for j=1:numel(paths)
    info=meta{j};x=info.time_us;
    first=read_solution(info,1,1);last=read_solution(info,numel(x),1);
    if j>1
        gap=x(1)-previous_t;
        seam_error=max(abs(first-previous_last))/max(1,max(abs(previous_last)));
        assert(abs(gap)<=o.seam_time_tolerance_us,'Saved segments have a time gap or overlap.');
        assert(all(isfinite(first)) && seam_error<=o.seam_relative_tolerance, ...
            'Restart seam differs from the preceding saved complete state.');
        projection_gap=info.projection_normalized(1)-previous_projection;
        projection_scale=max([abs(info.projection_normalized(1)),abs(previous_projection),1e-30]);
        assert(abs(projection_gap)<=128*eps(projection_scale), ...
            'IVAssessment:ProjectionLedgerSeam', ...
            'Cumulative projection ledger was reset or changed across a segment seam.');
        seam=struct('left_segment',paths{j-1},'right_segment',paths{j}, ...
            'time_us',x(1),'time_gap_us',gap,'normalized_state_relative_error',seam_error, ...
            'projection_charge_gap_normalized',projection_gap);
        seams=[seams,seam]; %#ok<AGROW>
    end
    previous_last=last;previous_t=x(end);previous_projection=info.projection_normalized(end);
    cols=find(x>=history_start-1e-9 & x<=finish+1e-9);
    keep=indices{j};next_keep=1;
    for lo=cols(1):o.read_block_samples:cols(end)
        hi=min(cols(end),lo+o.read_block_samples-1);Y=read_solution(info,lo,hi-lo+1);
        raw=reshape(Y(1:4*n,:),n,4,[])*m.density_scale;
        count=hi-lo+1;minimum=reshape(min(raw,[],1),4,count)';
        finite=all(isfinite(Y),1)';
        negatives=reshape(sum(raw<0,1),4,count)';
        charged=reshape(raw(:,2,:)-raw(:,1,:)-raw(:,3,:),n,count);
        gas_charge=2*pi*100*m.e*(w'*charged);
        charged_inventory=2*pi*(w'*reshape(sum(abs(raw(:,1:3,:)),2),n,count))/m.density_scale;
        invariant_raw=2*pi*(w'*charged)/m.density_scale+Y(end,:);
        projection_charge=info.projection_normalized(lo:hi);
        invariant_corrected=invariant_raw-projection_charge;
        budget_defect=abs(invariant_corrected-o.initial_charge_invariant_normalized);
        budget_floor=o.charge_floor_multiplier*(o.charge_integral_abs_tolerance_normalized+ ...
            2*pi*sum(w)*sum(o.density_abs_tolerance_cm3(1:3))/m.density_scale);
        budget_allowed=o.charge_inventory_relative_tolerance*charged_inventory+budget_floor;
        phi=Y(4*n+1:5*n,:);
        ein=m.voltage_scale*(run.V0/m.voltage_scale-phi(1,:))/(m.r_cm(1)-m.r1_cm);
        eout=m.voltage_scale*phi(end,:)/(m.r2_cm-m.r_cm(end));
        gauss_charge=2*pi*100*m.eps0*(m.r2_cm*eout-m.r1_cm*ein);
        electrode_charge_scale=2*pi*100*m.eps0*(abs(m.r2_cm*eout)+abs(m.r1_cm*ein));
        particle_scale=max(abs(gas_charge),charged_inventory*m.e*m.density_scale*100);
        particle_scale=max(particle_scale,o.charge_floor_C_m);
        gauss_defect=abs(gauss_charge-gas_charge);
        rawGauss=[rawGauss,gauss_defect./max(particle_scale,electrode_charge_scale)]; %#ok<AGROW>
        rawGaussParticle=[rawGaussParticle,gauss_defect./particle_scale]; %#ok<AGROW>
        rawGaussDefectC=[rawGaussDefectC,gauss_defect]; %#ok<AGROW>
        rawBudgetRatio=[rawBudgetRatio,budget_defect./budget_allowed]; %#ok<AGROW>
        rawBudgetDefectC=[rawBudgetDefectC,budget_defect*m.e*m.density_scale*100]; %#ok<AGROW>
        rawBudgetAllowedC=[rawBudgetAllowedC,budget_allowed*m.e*m.density_scale*100]; %#ok<AGROW>
        rawLocalBudgetDefectC=[rawLocalBudgetDefectC,abs(invariant_corrected-o.point_start_charge_invariant_normalized)*m.e*m.density_scale*100]; %#ok<AGROW>
        rawUncorrectedBudgetDefectC=[rawUncorrectedBudgetDefectC,abs(invariant_raw-o.initial_charge_invariant_normalized)*m.e*m.density_scale*100]; %#ok<AGROW>
        rawProjectionChargeC=[rawProjectionChargeC,projection_charge*m.e*m.density_scale*100]; %#ok<AGROW>
        rawT=[rawT,x(lo:hi)];rawMin=[rawMin;minimum]; %#ok<AGROW>
        rawFinite=[rawFinite;finite];rawNegCount=[rawNegCount;negatives]; %#ok<AGROW>
        while next_keep<=numel(keep) && keep(next_keep)<=hi
            k=keep(next_keep);next_keep=next_keep+1;
            if k<lo,continue;end
            y=Y(:,k-lo+1);used=used+1;
            T(used)=x(k);source_id(used)=j;source_column(used)=k;
            projection(used)=info.projection_normalized(k);
            d=reshape(y(1:4*n),n,4)*m.density_scale;
            density(:,:,used)=d;
            sample_nonnegative(used)=all(isfinite(d(:))) && all(d(:)>=0);
            admissible=all(isfinite(y)) && all(min(d,[],1)>=-o.density_abs_tolerance_cm3);
            sample_admissible(used)=admissible;
            if ~admissible,continue;end
            % Use the actual model diagnostic and saved state without repair.
            [~,z]=radial_rhs(T(used),y,m,run);
            f=radial_field(m,y(4*n+1:5*n),run.V0/m.voltage_scale);
            E(:,used)=f.cell;
            I(used)=z.current_A_m;components(used,:)=z.current_components_A_m;
            Q(used)=z.net_charge_C_m;Emax(used)=z.max_E_V_cm;
            c=rebuild_reaction_coefficients(max(abs(f.cell),1e-12),m.A8_mode);
            impact(used)=2*pi*100*sum(w.*c.alpha_cm1.*c.speed_e_cm_s.*d(:,1));
            qgauss=2*pi*100*m.eps0*(m.r2_cm*f.face(end)-m.r1_cm*f.face(1));
            qscale=max([abs(Q(used)),2*pi*100*m.e*sum(w.*sum(abs(d(:,1:3)),2)),o.charge_floor_C_m]);
            gauss(used)=abs(qgauss-Q(used))/qscale;
            invariant(used)=2*pi*sum(w.*(d(:,2)-d(:,1)-d(:,3)))/m.density_scale+y(end)-projection(used);
        end
    end
end
assert(used==capacity && all(diff(T)>0),'Diagnostic time/column assembly failed.');
rho=reshape(density(:,2,:)-density(:,1,:)-density(:,3,:),n,capacity);
inventory=zeros(capacity,4);negative_inventory=zeros(capacity,4);
for s=1:4
    field=reshape(density(:,s,:),n,capacity);
    inventory(:,s)=(2*pi*100*(w'*field))';
    negative_inventory(:,s)=(2*pi*100*(w'*max(-field,0)))';
end
minimum=reshape(min(density,[],1),4,capacity)';
peak_ne=reshape(max(density(:,1,:),[],1),1,capacity);
tol=o.relative_tolerance;
rawAdmissible=rawFinite & all(rawMin>=-o.density_abs_tolerance_cm3,2);
tail_raw=rawT>=analysis_start-1e-8 & rawT<=finish+1e-8;
tail=find(T>=max(analysis_start,T(1))-1e-8);
tail_valid=all(sample_admissible(tail)) && all(isfinite(I(tail)));
observed=summary_current(T(tail),I(tail),components(tail,:));
observed.components_order={'electron','positive','negative'};
age=finish-o.initial_time_us;age_ok=age>=minimum_age-1e-8;
coverage_ok=T(1)<=analysis_start+2*o.sample_interval_us && numel(tail)>=3;
windows=struct([]);
for k=1:o.required_windows
    a=finish-(o.required_windows-k+1)*o.window_us;b=a+o.window_us;
    ix=find(T>=a-1e-8 & T<=b+1e-8);
    raw_ix=rawT>=a-1e-8 & rawT<=b+1e-8;
    if numel(ix)<3 || isempty(find(raw_ix,1)),continue;end
    covered=T(ix(1))<=a+2*o.sample_interval_us && T(ix(end))>=b-2*o.sample_interval_us;
    raw_ok=all(rawAdmissible(raw_ix));valid=raw_ok && all(sample_admissible(ix)) && all(isfinite(I(ix)));
    curr=summary_current(T(ix),I(ix),components(ix,:));
    ac=activity_summary(T(ix),I(ix),peak_ne(ix),impact(ix),o);
    row=struct('requested_start_us',a,'requested_end_us',b, ...
        'actual_start_us',T(ix(1)),'actual_end_us',T(ix(end)), ...
        'samples',numel(ix),'covered',covered,'raw_saved_states_admissible',raw_ok, ...
        'strict_nonnegative_saved_states',all(rawMin(raw_ix,:)>=0,'all'), ...
        'maximum_diagnostic_gap_us',max(diff(T(ix))), ...
        'mean_current_A_m',curr.mean,'peak_current_A_m',curr.peak,'valley_current_A_m',curr.valley, ...
        'I_relative_range',relative_range(T(ix),I(ix),o.current_floor_A_m), ...
        'Q_relative_range',relative_range(T(ix),Q(ix),o.charge_floor_C_m), ...
        'positive_inventory_relative_range',relative_range(T(ix),inventory(ix,2),o.inventory_floor_per_m), ...
        'E_L1_endpoint',NaN,'np_L1_endpoint',NaN,'rho_L1_endpoint',NaN, ...
        'E_L1_max_excursion',NaN,'np_L1_max_excursion',NaN,'rho_L1_max_excursion',NaN, ...
        'species_L1_max_excursion',nan(1,4),'species_inventory_relative_range',nan(1,4), ...
        'activity',ac,'passes_stationary',false,'passes_extinction',false);
    if valid
        row.E_L1_endpoint=l1(E(:,ix(end)),E(:,ix(1)),w,o.field_floor_V_cm);
        row.np_L1_endpoint=l1(reshape(density(:,2,ix(end)),n,1),reshape(density(:,2,ix(1)),n,1),w,o.density_abs_tolerance_cm3(2));
        row.rho_L1_endpoint=l1(rho(:,ix(end)),rho(:,ix(1)),w,o.space_charge_floor_cm3);
        row.E_L1_max_excursion=excursion(E(:,ix),w,o.field_floor_V_cm);
        row.np_L1_max_excursion=excursion(reshape(density(:,2,ix),n,[]),w,o.density_abs_tolerance_cm3(2));
        row.rho_L1_max_excursion=excursion(rho(:,ix),w,o.space_charge_floor_cm3);
        for s=1:4
            row.species_L1_max_excursion(s)=excursion(reshape(density(:,s,ix),n,[]),w,o.density_abs_tolerance_cm3(s));
            row.species_inventory_relative_range(s)=relative_range(T(ix),inventory(ix,s),o.inventory_floor_per_m);
        end
        core=[row.I_relative_range,row.Q_relative_range,row.positive_inventory_relative_range, ...
            row.E_L1_max_excursion,row.np_L1_max_excursion,row.rho_L1_max_excursion];
        resolved=max(diff(T(ix)))<=o.maximum_gap_factor*o.sample_interval_us;
        row.passes_stationary=covered && resolved && all(core<=tol) && ac.active;
        row.passes_extinction=covered && resolved && all(core(2:end)<=tol) && ac.extinct;
    end
    windows=[windows,row]; %#ok<AGROW>
end
tail_activity=activity_summary(T(tail),I(tail),peak_ne(tail),impact(tail),o);
cycle=assess_cycles(T,I,components,Q,E,density,rho,w,tail,m,o,source_id,source_column,paths);
cycle_checks=check_cycle_saved_states(cycle,rawT,rawAdmissible,rawMin,rawGauss, ...
    rawBudgetRatio,T,I,peak_ne,impact,o);
rich=read_rich_scalars(paths,o);
current_sampling=compare_scalar_sampling(rich,observed,o);
cycle_sampling=compare_scalar_sampling(rich,cycle.current,o);
integrity=struct('all_retained_tail_saved_states_checked',true, ...
    'projection_ledger_required',o.require_projection_ledger, ...
    'projection_ledger_present',projection_enabled, ...
    'charge_budget_formula','Qgas + Qphysical_boundary - Qprojection - initial_reference', ...
    'physical_boundary_state_unchanged_by_assessment',true, ...
    'maximum_uncorrected_charge_budget_defect_C_m',max_finite(rawUncorrectedBudgetDefectC(tail_raw)), ...
    'projection_charge_C_m_range',[min(rawProjectionChargeC(tail_raw)),max(rawProjectionChargeC(tail_raw))], ...
    'projection_charge_at_retained_start_C_m',rawProjectionChargeC(1), ...
    'projection_charge_at_endpoint_C_m',rawProjectionChargeC(end), ...
    'projection_caveat','Separate numerical particle/charge injection; small net charge can hide cancelling per-species corrections. This check is not a bound on projection-induced solution bias.', ...
    'gauss_relative_threshold',o.gauss_relative_tolerance, ...
    'gauss_normalization','max(gas net charge, total absolute charged inventory, electrode charge scale, absolute charge floor)', ...
    'maximum_gauss_relative_residual',max_finite(rawGauss(tail_raw)), ...
    'maximum_particle_normalized_gauss_reference',max_finite(rawGaussParticle(tail_raw)), ...
    'maximum_absolute_gauss_defect_C_m',max_finite(rawGaussDefectC(tail_raw)), ...
    'charge_inventory_relative_tolerance',o.charge_inventory_relative_tolerance, ...
    'charge_integral_absolute_tolerance_normalized',o.charge_integral_abs_tolerance_normalized, ...
    'charge_floor_multiplier',o.charge_floor_multiplier, ...
    'charge_allowance_formula','0.001*charged_inventory_normalized + 10*(1e-10 + 2*pi*sum(volume)*sum(charged_density_AbsTol)/density_scale)', ...
    'maximum_charge_budget_defect_to_allowance',max_finite(rawBudgetRatio(tail_raw)), ...
    'maximum_absolute_charge_budget_defect_C_m',max_finite(rawBudgetDefectC(tail_raw)), ...
    'maximum_absolute_point_local_charge_budget_defect_C_m',max_finite(rawLocalBudgetDefectC(tail_raw)), ...
    'global_reference_charge_invariant_normalized',o.initial_charge_invariant_normalized, ...
    'point_start_charge_invariant_normalized',o.point_start_charge_invariant_normalized, ...
    'charge_budget_allowance_C_m_range',[min(rawBudgetAllowedC(tail_raw)),max(rawBudgetAllowedC(tail_raw))], ...
    'passes',all(isfinite(rawGauss(tail_raw))) && all(rawGauss(tail_raw)<=o.gauss_relative_tolerance) && ...
        all(isfinite(rawBudgetRatio(tail_raw))) && all(rawBudgetRatio(tail_raw)<=1));
windows_ok=numel(windows)==o.required_windows && all([windows.covered]);
raw_ok=any(tail_raw) && all(rawAdmissible(tail_raw));
nonnegative=any(tail_raw) && all(rawMin(tail_raw,:)>=0,'all');
evidence_raw=tail_raw;
if cycle.qualified
    evidence_raw=evidence_raw | (rawT>=cycle_checks.window_us(1)-1e-8 & rawT<=cycle_checks.window_us(2)+1e-8);
    % A qualifying long-cycle interval may extend before the static tail.
    % Do not report strict nonnegativity based only on the shorter interval.
    nonnegative=all(rawMin(evidence_raw,:)>=0,'all');
end
numerical_status='strict_nonnegative_saved_samples';
if ~all(rawFinite(evidence_raw)),numerical_status='nonfinite_saved_state';
elseif ~all(rawAdmissible(evidence_raw)),numerical_status='negative_beyond_declared_absolute_tolerance';
elseif ~nonnegative,numerical_status='negative_within_declared_absolute_tolerance';end
report=struct('qualified',false,'stable',false,'state_kind','unqualified_developing', ...
    'voltage_V',run.V0,'inner_radius_mm',m.r1_cm*10,'outer_radius_mm',m.r2_cm*10,'nr',n, ...
    'end_us',finish,'physical_age_us',age,'point_voltage_age_us',age, ...
    'scan_elapsed_us',o.scan_elapsed_start_us+age,'initial_net_charge_C_m',o.initial_net_charge_C_m, ...
    'point_origin',point_origin,'ion_vacuum_transit_us',transit, ...
    'minimum_background_age_us',minimum_age,'minimum_age_satisfied',age_ok, ...
    'window_us',o.window_us,'required_windows',o.required_windows,'required_complete_cycles',o.minimum_complete_cycles, ...
    'relative_threshold',tol,'sample_interval_us_requested',o.sample_interval_us, ...
    'diagnostic_samples',capacity,'maximum_diagnostic_gap_us',max(diff(T)), ...
    'diagnostic_time_semantics','Stored nonnegative accepted/projected-right states; output spacing is not accepted-step dt; no interpolation over projection jumps.', ...
    'retained_history_start_us',T(1),'retained_history_end_us',T(end), ...
    'input_segment_count',numel(all_paths),'retained_segment_count',numel(paths),'retained_segments',{paths}, ...
    'restart_seams',seams,'numerical_density_status',numerical_status, ...
    'strict_nonnegative',nonnegative,'all_tail_saved_samples_admissible',raw_ok, ...
    'numerical_evidence_window_us',[min(rawT(evidence_raw)),max(rawT(evidence_raw))], ...
    'sampled_min_density_cm3',min(rawMin(evidence_raw,:),[],1), ...
    'negative_density_entry_counts',sum(rawNegCount(evidence_raw,:),1), ...
    'density_absolute_tolerance_cm3',o.density_abs_tolerance_cm3, ...
    'density_clipping',projection_enabled,'projection_charge_accounted',projection_enabled, ...
    'charge_budget_formula','Qgas + Qphysical_boundary - Qprojection = original_reference', ...
    'mean_current_A_m',NaN,'peak_current_A_m',NaN,'valley_current_A_m',NaN, ...
    'mean_components_A_m',nan(1,3),'period_us',NaN, ...
    'observed_tail_mean_A_m',observed.mean,'observed_tail_peak_A_m',observed.peak, ...
    'observed_tail_valley_A_m',observed.valley,'observed_tail_mean_components_A_m',observed.components, ...
    'observed_tail_window_us',[T(tail(1)),T(tail(end))], ...
    'activity',tail_activity,'windows',windows,'cycle',cycle,'cycle_saved_state_checks',cycle_checks, ...
    'current_sampling_check',current_sampling,'cycle_current_sampling_check',cycle_sampling,'integrity',integrity, ...
    'observed_rich_tail_mean_A_m',current_sampling.rich_summary.mean, ...
    'maximum_gauss_relative_residual',integrity.maximum_gauss_relative_residual, ...
    'maximum_particle_normalized_gauss_reference',max_finite(gauss(tail)), ...
    'maximum_charge_invariant_normalized',max_finite(abs(invariant(tail))), ...
    'species_order',{{'electron','positive_ion','negative_ion','metastable'}}, ...
    'current_component_order',{{'electron','positive','negative'}},'current_units','A/m', ...
    'self_sustained_corona',false,'all_chemistry_pointwise_steady_claimed',false, ...
    'experimental_validation',false,'grid_or_tolerance_convergence_claimed',false, ...
    'options',o,'selected_peak',struct(),'selected_valley',struct(),'selected_stationary',struct(), ...
    'seed_protocol','The original6kV finite seed evolved to an unqualified300us endpoint; the user explicitly authorized its step to6500V. This continuation starts from that completed6500V100us state. Only later steps require qualified endpoints; no reseeding or sustained source.', ...
    'exact_zero_absorbing_state_risk','With all four species exactly zero, this source-free model cannot restart by voltage increase alone; residual metastable-negative-ion detachment is assessed from the actual full state.', ...
    'reason','Current/spatial history has not met the declared qualification conditions.');

if ~raw_ok || ~tail_valid || (cycle.qualified && ~cycle_checks.numerically_admissible)
    report.state_kind='unqualified_numerical_samples';
    report.reason='Retained assessment states contain nonfinite data or negative densities beyond the declared absolute-tolerance scale.';
elseif ~age_ok || ~coverage_ok || ~windows_ok
    report.state_kind='unqualified_insufficient_age_or_history';
    report.reason='Need the declared minimum age and three complete stability windows; an initial seed transient is not a DC I-V value.';
elseif ~integrity.passes || (cycle.qualified && ~cycle_checks.integrity_passes)
    report.state_kind='unqualified_charge_or_gauss_integrity';
    report.reason='A retained tail saved state exceeds the fixed Gauss or cumulative charge-budget integrity allowance.';
elseif ~current_sampling.passes || (cycle.qualified && ~cycle_sampling.passes)
    report.state_kind='unqualified_current_sampling_resolution';
    report.reason='The stored field-state current mean/peak/valley does not agree within the declared tolerance with the richer actual accepted/projected-right scalar history, or that history is missing.';
elseif cycle.recent_prominent_underresolved_cycles>0 && cycle.visible_oscillation && ~cycle.qualified
    report.state_kind='unqualified_underresolved_oscillations';
    report.reason='The most recent pulse cycles have fewer than the minimum stored samples; an older unresolved pulse does not veto three later complete resolved repeating cycles.';
elseif all([windows.passes_stationary]) && ~cycle.visible_oscillation
    report.qualified=true;report.stable=true;report.state_kind='stationary_corona_candidate';
    report.self_sustained_corona=true;
    report=assign_current(report,observed);
    report=assign_current(report,current_sampling.rich_summary);
    report.selected_stationary=source_ref(capacity,T,source_id,source_column,paths);
    report.reason='Current, field, positive ions and net space charge pass three stationary windows after the minimum age; trace-species drift is reported separately.';
elseif cycle_checks.activity.active && cycle.qualified
    report.qualified=true;report.stable=true;report.state_kind='periodic_corona_candidate';
    report.self_sustained_corona=true;report.period_us=cycle.period_us;
    report=assign_current(report,cycle.current);
    report=assign_current(report,cycle_sampling.rich_summary);
    report.selected_peak=cycle.selected_peak;report.selected_valley=cycle.selected_valley;
    report.reason='At least three complete, resolved cycles pass the current-statistic spread checks and adjacent-cycle same-phase field/positive-ion/net-charge comparisons; every trailing saved diagnostic state remains consistent with the preceding cycle through the endpoint. These spatial comparisons are adjacent-cycle, not an all-pairs bound.';
elseif all([windows.passes_extinction]) && ~cycle.visible_oscillation
    report.qualified=true;report.stable=true;report.state_kind='extinct_candidate';
    report=assign_current(report,observed);
    report=assign_current(report,current_sampling.rich_summary);
    report.reason='After the seed-clearing age, all three windows are electrically quiet below all activity screens with stable residual spatial fields; report the actual residual current, not an invented zero.';
end
if report.qualified && ~nonnegative
    report.numerical_floor_present=true;
    if projection_enabled
        report.reason=[report.reason,' Small raw negative values remain in saved assessment states despite a projected producing integrator; strict saved-state nonnegativity is not established.'];
    else
        report.reason=[report.reason,' Small raw negative values remain within declared absolute-tolerance scales; no clipping or strict-nonnegative validation is claimed.'];
    end
else
    report.numerical_floor_present=~nonnegative;
end
if ~isempty(windows)
    report.metastable_inventory_relative_ranges=[windows.species_inventory_relative_range];
    report.metastable_inventory_relative_ranges=report.metastable_inventory_relative_ranges(4:4:end);
else
    report.metastable_inventory_relative_ranges=[];
end
report.interpretation=['Qualification is model-level electrical/spatial evidence under a finite-seed DC protocol. ', ...
    'It is not full chemical equilibrium, proof against sub-sampling oscillations, a measured inception threshold, ', ...
    'or experimental validation. Unqualified observed-tail currents must not be labelled steady I-V values.'];
if projection_enabled
    report.interpretation=[report.interpretation,' The producing integration explicitly projects accepted negative densities. ', ...
        'Its cumulative signed numerical charge is removed only from the accounting defect, never from the physical boundary integral or fields. ', ...
        'Qualification here does not establish negligible projection bias; per-species correction inventories remain separately required evidence.'];
end
report.IV_current_statistics_source='Qualified values use the richer solver_scalar_history.csv time integral after the stored-field sampling comparison passes.';

source_run=cell(capacity,1);
for k=1:capacity,[~,source_run{k}]=fileparts(paths{source_id(k)});end
diagnostics=table(T',I',components(:,1),components(:,2),components(:,3),I',Q',Emax', ...
    E(1,:)',inventory(:,1),inventory(:,2),inventory(:,3),inventory(:,4), ...
    minimum(:,1),minimum(:,2),minimum(:,3),minimum(:,4),impact', ...
    negative_inventory(:,1),negative_inventory(:,2),negative_inventory(:,3),negative_inventory(:,4), ...
    sample_admissible',sample_nonnegative',projection'*m.e*m.density_scale*100, ...
    (invariant'-o.initial_charge_invariant_normalized)*m.e*m.density_scale*100,source_run,source_column', ...
    'VariableNames',{'time_us','I_A_m','Ie_A_m','Ip_A_m','In_A_m','particle_A_m','charge_C_m','max_E_V_cm', ...
    'anode_cell_E_V_cm','electron_per_m','positive_per_m','negative_per_m','metastable_per_m', ...
    'ne_min_cm3','np_min_cm3','nn_min_cm3','nm_min_cm3','impact_pairs_per_m_s', ...
    'negative_electron_inventory_per_m','negative_positive_inventory_per_m','negative_negative_inventory_per_m','negative_metastable_inventory_per_m', ...
    'numerically_admissible','strict_nonnegative','projection_charge_C_m','corrected_charge_defect_C_m', ...
    'source_run','source_column_matlab'});
end

function o=defaults(overrides)
o=struct('window_us',100,'required_windows',3,'history_window_count',4, ...
    'maximum_history_segments',30,'adaptive_cycle_history',true, ...
    'required_ion_transits',2,'minimum_age_us',0,'initial_time_us',0, ...
    'relative_tolerance',.02,'sample_interval_us',.02,'maximum_gap_factor',2.5, ...
    'minimum_complete_cycles',3,'minimum_samples_per_cycle',20,'phase_bins',8, ...
    'minimum_extremum_separation_us',.1,'pulse_relative_prominence',.01, ...
    'pulse_absolute_prominence_A_m',1e-11,'current_floor_A_m',1e-9, ...
    'screen_current_A_m',1e-9,'screen_peak_electron_cm3',100,'screen_impact_pairs_per_m_s',1e6, ...
    'density_abs_tolerance_cm3',[.001,1,1,1],'space_charge_floor_cm3',1, ...
    'field_floor_V_cm',1,'charge_floor_C_m',1e-18,'inventory_floor_per_m',1, ...
    'expected_voltage_V',[],'expected_r1_cm',.01,'expected_r2_cm',2.2, ...
    'seam_time_tolerance_us',1e-7,'seam_relative_tolerance',1e-9,'read_block_samples',256, ...
    'scalar_filename','solver_scalar_history.csv','current_sampling_relative_tolerance',.02, ...
    'gauss_relative_tolerance',1e-5,'charge_inventory_relative_tolerance',1e-3, ...
    'charge_integral_abs_tolerance_normalized',1e-10,'charge_floor_multiplier',10, ...
    'initial_charge_invariant_normalized',0,'point_start_charge_invariant_normalized',NaN, ...
    'initial_net_charge_C_m',NaN,'scan_elapsed_start_us',0,'require_projection_ledger',true);
for names=fieldnames(overrides)'
    assert(isfield(o,names{1}),'Unknown assessment option: %s',names{1});o.(names{1})=overrides.(names{1});
end
assert(o.window_us>0 && o.sample_interval_us>0 && o.required_windows>=3 && o.minimum_complete_cycles>=3);
assert(o.history_window_count>=o.required_windows+1 && o.minimum_samples_per_cycle>=20 && o.phase_bins>=4);
assert(o.maximum_history_segments>=o.history_window_count && o.maximum_history_segments<=30 && fix(o.maximum_history_segments)==o.maximum_history_segments);
assert(o.pulse_relative_prominence>0 && o.pulse_relative_prominence<=o.relative_tolerance);
assert(o.pulse_absolute_prominence_A_m>=0 && o.pulse_absolute_prominence_A_m<=o.relative_tolerance*o.current_floor_A_m);
assert(numel(o.density_abs_tolerance_cm3)==4 && all(o.density_abs_tolerance_cm3>0));
o.density_abs_tolerance_cm3=reshape(o.density_abs_tolerance_cm3,1,4);
end

function assert_same_model(a,b)
names={'nr','r_edges_cm','r_cm','volume_cm2_per_rad','mu','e','eps0','r1_cm','r2_cm', ...
    'density_scale','voltage_scale','time_scale_s','A8_mode','photo_yield','Apo22'};
for k=1:numel(names)
    assert(isfield(a,names{k}) && isfield(b,names{k}) && isequaln(a.(names{k}),b.(names{k})), ...
        'Saved model metadata differs across segments: %s',names{k});
end
end

function info=solution_info(file,n,require_projection_ledger)
info=struct('file',file,'time_us',[],'hdf5',false,'dimensions',[],'loaded_y',[], ...
    'has_projection_ledger',false,'projection_normalized',[]);
try
    x=double(h5read(file,'/sol/x'));h=h5info(file,'/sol/y');
    info.hdf5=true;info.time_us=reshape(x,1,[]);info.dimensions=h.Dataspace.Size;
catch
    S=load(file,'sol');assert(isfield(S,'sol') && isfield(S.sol,'x') && isfield(S.sol,'y'));
    info.time_us=reshape(double(S.sol.x),1,[]);info.loaded_y=double(S.sol.y);info.dimensions=size(info.loaded_y);
end
if info.hdf5
    try
        info.projection_normalized=reshape(double(h5read(file,'/sol/projection_charge_normalized')),1,[]);
        info.has_projection_ledger=true;
    catch err
        if require_projection_ledger
            error('IVAssessment:MissingProjectionLedger','Cannot read required per-frame projection ledger in %s: %s',file,err.message);
        end
    end
else
    if isfield(S.sol,'projection_charge_normalized')
        info.projection_normalized=reshape(double(S.sol.projection_charge_normalized),1,[]);
        info.has_projection_ledger=true;
    end
end
assert(~require_projection_ledger || info.has_projection_ledger, ...
    'IVAssessment:MissingProjectionLedger','Missing sol.projection_charge_normalized in %s.',file);
if info.has_projection_ledger
    assert(numel(info.projection_normalized)==numel(info.time_us) && ...
        isreal(info.projection_normalized) && all(isfinite(info.projection_normalized)), ...
        'IVAssessment:InvalidProjectionLedger','Projection ledger must be finite and aligned one-to-one with saved fields.');
else
    info.projection_normalized=zeros(size(info.time_us));
end
assert(all(isfinite(info.time_us)) && numel(info.time_us)>=2 && all(diff(info.time_us)>0),'Invalid saved times.');
assert(numel(info.dimensions)==2 && any(info.dimensions==8*n+1) && any(info.dimensions==numel(info.time_us)), ...
    'Saved state dimensions do not match nr and time.');
end

function y=read_solution(info,start,count)
if ~info.hdf5,y=info.loaded_y(:,start:start+count-1);return;end
ns=numel(info.time_us);
if info.dimensions(2)==ns
    y=double(h5read(info.file,'/sol/y',[1,start],[info.dimensions(1),count]));
else
    y=double(h5read(info.file,'/sol/y',[start,1],[count,info.dimensions(2)]))';
end
if count==1,y=y(:);end
end

function s=summary_current(t,I,C)
s=struct('mean',NaN,'peak',NaN,'valley',NaN,'components',nan(1,3),'start_us',NaN,'end_us',NaN);
if numel(t)<2 || ~all(isfinite(I)) || ~all(isfinite(C(:))) || t(end)<=t(1),return;end
s.mean=weighted_mean(t,I);s.peak=max(I);s.valley=min(I);s.components=weighted_mean(t,C);
s.start_us=t(1);s.end_us=t(end);
end

function v=weighted_mean(t,y)
t=t(:);if isvector(y),y=y(:);end
v=trapz(t,y,1)/(t(end)-t(1));
end

function v=relative_range(t,y,floor_value)
if numel(y)<2 || ~all(isfinite(y)),v=NaN;return;end
v=(max(y)-min(y))/max(abs(weighted_mean(t,y)),floor_value);
end

function value=l1(a,b,w,floor_value)
value=sum(w.*abs(a-b))/max(sum(w.*abs(b)),sum(w)*floor_value);
end

function value=excursion(A,w,floor_value)
value=max(sum(w.*abs(A-A(:,1)),1))/max(sum(w.*abs(A(:,1))),sum(w)*floor_value);
end

function a=activity_summary(t,I,ne,impact,o)
a=struct('mean_abs_current_A_m',NaN,'max_abs_current_A_m',NaN, ...
    'mean_peak_electron_cm3',NaN,'max_peak_electron_cm3',NaN, ...
    'mean_impact_pairs_per_m_s',NaN,'max_impact_pairs_per_m_s',NaN, ...
    'current_screen_A_m',o.screen_current_A_m,'electron_screen_cm3',o.screen_peak_electron_cm3, ...
    'impact_screen_pairs_per_m_s',o.screen_impact_pairs_per_m_s,'active',false,'extinct',false);
if numel(t)<2 || ~all(isfinite([I(:);ne(:);impact(:)])),return;end
a.mean_abs_current_A_m=weighted_mean(t,abs(I));a.max_abs_current_A_m=max(abs(I));
a.mean_peak_electron_cm3=weighted_mean(t,ne);a.max_peak_electron_cm3=max(ne);
a.mean_impact_pairs_per_m_s=weighted_mean(t,impact);a.max_impact_pairs_per_m_s=max(impact);
a.active=a.mean_abs_current_A_m>o.screen_current_A_m && a.mean_peak_electron_cm3>o.screen_peak_electron_cm3 && a.mean_impact_pairs_per_m_s>o.screen_impact_pairs_per_m_s;
a.extinct=a.max_abs_current_A_m<=o.screen_current_A_m && a.max_peak_electron_cm3<=o.screen_peak_electron_cm3 && a.max_impact_pairs_per_m_s<=o.screen_impact_pairs_per_m_s;
end

function c=assess_cycles(T,I,C,Q,E,D,rho,w,tail,m,o,source_id,source_column,paths)
c=struct('qualified',false,'visible_oscillation',false,'complete_cycles_detected',0, ...
    'prominent_underresolved_cycles',0,'recent_prominent_underresolved_cycles',0, ...
    'cycle_detection_relative_prominence',o.pulse_relative_prominence, ...
    'cycle_detection_absolute_prominence_A_m',o.pulse_absolute_prominence_A_m, ...
    'history_search_start_us',NaN,'history_search_end_us',T(end), ...
    'period_us',NaN,'periods_us',[], ...
    'samples_per_cycle',[],'maximum_gaps_us',[],'valley_times_us',[],'peak_times_us',[], ...
    'period_relative_spread',NaN,'peak_relative_spread',NaN,'valley_relative_spread',NaN, ...
    'cycle_mean_relative_spread',NaN,'same_phase_E_L1',[],'same_phase_np_L1',[], ...
    'same_phase_rho_L1',[],'same_phase_species_inventory_spread',[], ...
    'same_phase_spatial_comparison','Adjacent complete cycles at the same saved phase; not an all-pairs or whole-train spatial bound.', ...
    'same_phase_species_inventory_spread_role','Diagnostic range across the selected cycles for all four species; not a qualification gate or a claim of trace-species equilibrium.', ...
    'phase_sample_offsets_us',[],'phase_sample_indices',[],'recent_complete_cycle',false, ...
    'partial_tail_consistency',struct('passes',false,'reason','Three complete cycles are not yet available.'), ...
    'selected_peak',struct(),'selected_valley',struct(),'current',summary_current([],[],nan(0,3)), ...
    'note','Only actual saved states are used. Cycle detection is 1% by default, not a pulse-amplitude ceiling; cycle-to-cycle and same-phase tolerances remain 2%. At least three complete resolved recent cycles are required.');
if numel(tail)<5 || ~all(isfinite(I(tail))),return;end
% Older inadmissible states must neither supply evidence nor prevent a newer
% fully valid cycle train. Never bridge an invalid saved diagnostic state.
first_valid=1;bad=find(~isfinite(I),1,'last');
if ~isempty(bad),first_valid=bad+1;end
if numel(T)-first_valid+1<5,return;end
c.history_search_start_us=T(first_valid);
v=find(I(2:end-1)<=I(1:end-2) & I(2:end-1)<I(3:end))+1;
v=v(v>=first_valid & v<=numel(T));
kept=[];
for k=reshape(v,1,[])
    if isempty(kept) || T(k)-T(kept(end))>=o.minimum_extremum_separation_us
        kept(end+1)=k; %#ok<AGROW>
    elseif I(k)<I(kept(end)),kept(end)=k;end
end
if numel(kept)<2,return;end
nc=numel(kept)-1;prominent=false(1,nc);visible=prominent;resolved=false(1,nc);means=nan(1,nc);peaks=means;peakix=zeros(1,nc);
counts=zeros(1,nc);gaps=nan(1,nc);
for k=1:nc
    ix=kept(k):kept(k+1);means(k)=weighted_mean(T(ix),I(ix));[peaks(k),q]=max(I(ix));peakix(k)=ix(q);
    prominence=peaks(k)-max(I(kept(k)),I(kept(k+1)));
    prominent(k)=prominence>max(o.pulse_absolute_prominence_A_m,o.pulse_relative_prominence*abs(means(k)));
    % A ripple that still meets the original stationary 2% range must not
    % lose stationary eligibility merely because cycle detection is finer.
    visible(k)=prominence>o.relative_tolerance*max(abs(means(k)),o.current_floor_A_m);
    counts(k)=numel(ix)-1;gaps(k)=max(diff(T(ix)));
    resolved(k)=counts(k)>=o.minimum_samples_per_cycle && gaps(k)<=o.maximum_gap_factor*o.sample_interval_us;
end
c.complete_cycles_detected=nc;c.prominent_underresolved_cycles=sum(prominent & ~resolved);
c.visible_oscillation=any(visible & T(kept(2:end))>=T(tail(1)));
need=o.minimum_complete_cycles;
c.recent_prominent_underresolved_cycles=sum(prominent(max(1,nc-need+1):nc) & ~resolved(max(1,nc-need+1):nc));
if nc<need,return;end
% The most recent complete cycles must themselves pass; an earlier pulse
% train followed by extinction or a nonrepeating tail cannot supply an I-V.
last=nc-need+1:nc;vv=kept(nc-need+1:nc+1);
period=diff(T(vv));c.periods_us=period;c.period_us=mean(period);
c.samples_per_cycle=counts(last);c.maximum_gaps_us=gaps(last);
c.valley_times_us=T(vv);c.peak_times_us=T(peakix(last));
c.recent_complete_cycle=T(end)-T(vv(end))<=1.25*max(period);
c.period_relative_spread=range_relative(period,realmin);
c.peak_relative_spread=range_relative(peaks(last),o.current_floor_A_m);
c.valley_relative_spread=range_relative(I(vv),o.current_floor_A_m);
c.cycle_mean_relative_spread=range_relative(means(last),o.current_floor_A_m);
phase_index=zeros(need,o.phase_bins);offset=zeros(need,o.phase_bins);
for k=1:need
    for b=1:o.phase_bins
        target=T(vv(k))+(b-1)/o.phase_bins*period(k);
        eligible=vv(k):vv(k+1);[offset(k,b),q]=min(abs(T(eligible)-target));phase_index(k,b)=eligible(q);
    end
end
c.phase_sample_indices=phase_index;c.phase_sample_offsets_us=offset;
de=zeros(need-1,o.phase_bins);dp=de;dr=de;species=zeros(need,o.phase_bins,4);
for k=1:need
    for b=1:o.phase_bins
        ix=phase_index(k,b);
        for s=1:4,species(k,b,s)=2*pi*100*sum(w.*D(:,s,ix));end
        if k>1
            prev=phase_index(k-1,b);
            de(k-1,b)=l1(E(:,ix),E(:,prev),w,o.field_floor_V_cm);
            dp(k-1,b)=l1(D(:,2,ix),D(:,2,prev),w,o.density_abs_tolerance_cm3(2));
            dr(k-1,b)=l1(rho(:,ix),rho(:,prev),w,o.space_charge_floor_cm3);
        end
    end
end
species_spread=zeros(o.phase_bins,4);
for b=1:o.phase_bins
    for s=1:4,species_spread(b,s)=range_relative(species(:,b,s),o.inventory_floor_per_m);end
end
c.same_phase_E_L1=de;c.same_phase_np_L1=dp;c.same_phase_rho_L1=dr;
c.same_phase_species_inventory_spread=species_spread;
phase_resolution=all(offset<=period(:)/(2*o.minimum_samples_per_cycle),'all');
metrics=[c.period_relative_spread,c.peak_relative_spread,c.valley_relative_spread, ...
    c.cycle_mean_relative_spread,max(de(:)),max(dp(:)),max(dr(:)),range_relative(Q(vv),o.charge_floor_C_m)];
c.partial_tail_consistency=check_partial_cycle_tail(T,I,E,D,rho,w,vv(end-1:end),o);
c.qualified=all(prominent(last)) && all(resolved(last)) && c.recent_complete_cycle && ...
    phase_resolution && all(metrics<=o.relative_tolerance) && c.partial_tail_consistency.passes;
ix=vv(1):vv(end);c.current=summary_current(T(ix),I(ix),C(ix,:));
c.selected_peak=source_ref(peakix(end),T,source_id,source_column,paths);
c.selected_valley=source_ref(vv(end),T,source_id,source_column,paths);
c.maximum_phase_offset_fraction=max(offset./period(:),[],'all');
c.same_phase_Q_relative_spread=metrics(end);
c.trace_species_pointwise_equilibrium_claimed=false;
end

function p=check_partial_cycle_tail(T,I,E,D,rho,w,reference,o)
% The endpoint inherits the whole state, not just a completed-cycle average.
% Compare EVERY saved diagnostic state after the last complete valley to the
% preceding cycle at the same elapsed phase. Use nearest actual saved states;
% do not interpolate a state or wrap an unsupported >one-period tail.
last=reference(end);period=T(last)-T(reference(1));
tail=find(T>T(last)+o.seam_time_tolerance_us);
p=struct('passes',false,'reference_cycle_us',T(reference), ...
    'tail_window_us',[T(last),T(end)],'tail_duration_us',T(end)-T(last), ...
    'samples_compared',numel(tail),'reference_phase_covered',false,'phase_resolution_passes',false, ...
    'maximum_phase_offset_us',NaN,'maximum_phase_offset_fraction',NaN, ...
    'maximum_current_relative_difference',NaN,'maximum_E_L1',NaN, ...
    'maximum_np_L1',NaN,'maximum_rho_L1',NaN,'relative_threshold',o.relative_tolerance, ...
    'current_normalization','max(abs(previous same-phase current), current_floor_A_m)', ...
    'reason','The trailing saved states have not passed same-phase current and spatial comparisons.');
if isempty(tail)
    p.passes=true;p.reference_phase_covered=true;p.phase_resolution_passes=true;
    p.maximum_phase_offset_us=0;p.maximum_phase_offset_fraction=0;
    p.maximum_current_relative_difference=0;p.maximum_E_L1=0;p.maximum_np_L1=0;p.maximum_rho_L1=0;
    p.reason='The endpoint is the last complete-cycle valley; no trailing partial cycle exists.';return
end
targets=T(tail)-period;
p.reference_phase_covered=all(targets>=T(reference(1))-o.seam_time_tolerance_us & ...
    targets<=T(last)+o.seam_time_tolerance_us);
if ~p.reference_phase_covered
    p.reason='The trailing interval exceeds the available reference cycle; old complete cycles cannot qualify this endpoint.';return
end
eligible=reference(1):last;offset=nan(size(tail));metrics=nan(numel(tail),4);
for k=1:numel(tail)
    ix=tail(k);[offset(k),q]=min(abs(T(eligible)-targets(k)));prev=eligible(q);
    metrics(k,1)=abs(I(ix)-I(prev))/max(abs(I(prev)),o.current_floor_A_m);
    metrics(k,2)=l1(E(:,ix),E(:,prev),w,o.field_floor_V_cm);
    metrics(k,3)=l1(D(:,2,ix),D(:,2,prev),w,o.density_abs_tolerance_cm3(2));
    metrics(k,4)=l1(rho(:,ix),rho(:,prev),w,o.space_charge_floor_cm3);
end
p.maximum_phase_offset_us=max(offset);p.maximum_phase_offset_fraction=max(offset)/period;
p.phase_resolution_passes=all(offset<=period/(2*o.minimum_samples_per_cycle));
p.maximum_current_relative_difference=max(metrics(:,1));p.maximum_E_L1=max(metrics(:,2));
p.maximum_np_L1=max(metrics(:,3));p.maximum_rho_L1=max(metrics(:,4));
p.passes=p.phase_resolution_passes && all(isfinite(metrics),'all') && all(metrics<=o.relative_tolerance,'all');
if p.passes
    p.reason='All trailing saved diagnostic states repeat the preceding cycle in current and E/positive-ion/net-charge profiles at matched actual saved phases.';
else
    p.reason='The trailing partial cycle differs in current or spatial state, or is not phase-resolved; earlier repeated cycles cannot qualify the endpoint.';
end
end

function c=check_cycle_saved_states(cycle,rawT,admissible,rawMin,rawGauss,rawBudget,T,I,ne,impact,o)
% A long-period candidate may begin before the fixed stationary tail. Its
% entire selected three-cycle interval AND trailing partial cycle must pass
% the SAME numerical, Gauss, charge and activity checks, including saved
% states omitted from diagnostics. Current averages still use complete cycles.
c=struct('window_us',[cycle.current.start_us,T(end)], ...
    'complete_cycle_average_window_us',[cycle.current.start_us,cycle.current.end_us], ...
    'numerically_admissible',false,'strict_nonnegative',false, ...
    'integrity_passes',false,'raw_saved_state_count',0, ...
    'maximum_gauss_relative_residual',NaN,'maximum_charge_budget_defect_to_allowance',NaN, ...
    'activity',activity_summary([],[],[],[],o));
if ~all(isfinite(c.window_us)),return;end
raw=rawT>=c.window_us(1)-1e-8 & rawT<=c.window_us(2)+1e-8;
ix=T>=c.window_us(1)-1e-8 & T<=c.window_us(2)+1e-8;
c.raw_saved_state_count=sum(raw);
c.numerically_admissible=any(raw) && all(admissible(raw));
c.strict_nonnegative=any(raw) && all(rawMin(raw,:)>=0,'all');
c.maximum_gauss_relative_residual=max_finite(rawGauss(raw));
c.maximum_charge_budget_defect_to_allowance=max_finite(rawBudget(raw));
c.integrity_passes=any(raw) && all(isfinite(rawGauss(raw))) && all(rawGauss(raw)<=o.gauss_relative_tolerance) && ...
    all(isfinite(rawBudget(raw))) && all(rawBudget(raw)<=1);
c.activity=activity_summary(T(ix),I(ix),ne(ix),impact(ix),o);
end

function value=range_relative(x,floor_value)
value=(max(x)-min(x))/max(abs(mean(x)),floor_value);
end

function s=source_ref(k,T,id,column,paths)
s=struct('segment_dir',paths{id(k)},'solution_path',fullfile(paths{id(k)},'solution.mat'), ...
    'column_matlab',column(k),'time_us',T(k),'is_actual_saved_sample',true, ...
    'is_solver_accepted_step_claimed',false);
end

function r=assign_current(r,s)
r.mean_current_A_m=s.mean;r.peak_current_A_m=s.peak;r.valley_current_A_m=s.valley;
r.mean_components_A_m=s.components;r.IV_average_window_us=[s.start_us,s.end_us];
end

function v=max_finite(x)
x=x(isfinite(x));if isempty(x),v=NaN;else,v=max(x);end
end

function r=read_rich_scalars(paths,o)
% Bounded to the same actual retained segments as the field reader.
r=struct('available',false,'valid',false,'reason','Required scalar history is missing.', ...
    'time_us',[],'current',[],'components',zeros(0,3),'sources',struct([]), ...
    'time_semantics','Each actual time selects the last accepted/projected-right or verified-chunk state; strictly increasing, without deval across projection jumps.');
names={'time_us','I_A_m','Ie_A_m','Ip_A_m','In_A_m'};
for k=1:numel(paths)
    file=fullfile(paths{k},o.scalar_filename);
    if ~isfile(file),return;end
    try
        tab=readtable(file,'VariableNamingRule','preserve');
    catch err
        r.reason=['Could not read scalar history: ',err.message];return
    end
    if ~all(ismember(names,tab.Properties.VariableNames))
        r.reason='Scalar history lacks a required time/current component column.';return
    end
    data=tab{:,names};
    if size(data,1)<2 || ~all(isfinite(data),'all') || any(diff(data(:,1))<=0)
        r.reason='Scalar history has nonfinite values or invalid within-segment times.';return
    end
    if any(abs(data(:,2)-sum(data(:,3:5),2))>max(1e-12,1e-9*max(abs(data(:,2)),o.current_floor_A_m)))
        r.reason='Scalar total is inconsistent with the three conductive components.';return
    end
    r.sources=[r.sources,struct('file',file,'rows',height(tab),'start_us',data(1,1),'end_us',data(end,1))]; %#ok<AGROW>
    if ~isempty(r.time_us)
        if abs(data(1,1)-r.time_us(end))>o.seam_time_tolerance_us
            r.reason='Scalar segments have a time gap or overlap.';return
        end
        % Keep the preceding real boundary sample, discard the duplicate seam.
        data=data(2:end,:);
    end
    r.time_us=[r.time_us;data(:,1)];r.current=[r.current;data(:,2)]; %#ok<AGROW>
    r.components=[r.components;data(:,3:5)]; %#ok<AGROW>
end
r.available=true;r.valid=true;r.reason='Required retained scalar histories are finite and component-consistent.';
end

function c=compare_scalar_sampling(r,s,o)
c=struct('passes',false,'available',r.available,'scalar_history_valid',r.valid, ...
    'bounds_covered',false,'relative_threshold',o.current_sampling_relative_tolerance, ...
    'absolute_current_floor_A_m',o.current_floor_A_m,'diagnostic_summary',s, ...
    'rich_summary',summary_current([],[],nan(0,3)), ...
    'mean_relative_difference',NaN,'peak_relative_difference',NaN,'valley_relative_difference',NaN, ...
    'rich_samples',0,'sources',r.sources,'reason',r.reason);
if ~r.valid || ~isfinite(s.start_us) || ~isfinite(s.end_us),return;end
ix=find(r.time_us>=s.start_us-o.seam_time_tolerance_us & r.time_us<=s.end_us+o.seam_time_tolerance_us);
if numel(ix)<2,c.reason='Rich scalar interval contains fewer than two samples.';return;end
t=r.time_us(ix);
c.bounds_covered=abs(t(1)-s.start_us)<=o.seam_time_tolerance_us && abs(t(end)-s.end_us)<=o.seam_time_tolerance_us;
c.rich_samples=numel(ix);c.rich_summary=summary_current(t,r.current(ix),r.components(ix,:));
if ~c.bounds_covered,c.reason='The identical field-assessment endpoints are not present in the richer scalar history.';return;end
v=[s.mean,s.peak,s.valley];q=[c.rich_summary.mean,c.rich_summary.peak,c.rich_summary.valley];
difference=abs(v-q)./max(abs(q),o.current_floor_A_m);
c.mean_relative_difference=difference(1);c.peak_relative_difference=difference(2);c.valley_relative_difference=difference(3);
c.passes=all(isfinite(difference)) && all(difference<=o.current_sampling_relative_tolerance);
if c.passes,c.reason='Stored-field current mean, maximum and minimum agree with the richer scalar history.';
else,c.reason='Stored-field current statistics differ from the richer scalar history by more than the declared tolerance.';end
end
