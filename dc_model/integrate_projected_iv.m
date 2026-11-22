function out=integrate_projected_iv(m,run,y0,start_us,end_us,settings,options)
% Fixed-DC DAE with USER-AUTHORIZED accepted-state negative-density projection.
% RHS/Jacobian and physical boundary integral are unchanged. Projection is a
% separate jump: stop after a real accepted step, project, then restart ode15s.
% Every chunk has local time zero; reported time=chunk offset+solver local time.
% pieces(k).sol has LOCAL x and internal coordinates; never interpolate across
% a projection jump. In space_charge mode the potential component is u=phi-phiL.
% on_state(t,y,meta)->logical stop sees initial_right, accepted_left,
% projected_right and chunk_verified. The last is a verified nonnegative
% endpoint notification at the same time/step, dt=0, not an accepted step.
% max_steps_per_piece bounds ode15s' single-output dense-history buffer.
% A history_buffer_boundary restarts at the verified full state without a
% projection. BDF history is reinitialized; this is not a bitwise continuation.
% Raw accepted states may be negative; side/is_negative distinguishes them.
if nargin<7,options=struct();end
o=defaults(options);n=m.nr;nv=8*n+1;
assert(run.ramp_kV_us==0&&end_us>start_us,'Engine supports one fixed-voltage interval only.');
assert(numel(y0)==nv&&isfield(o.projection_ledger,'initial_charge_invariant_normalized'));
ledger=o.projection_ledger;y0=y0(:);timer=tic;ordinal=0;
phi_laplace=[];ip=4*n+1:5*n;
if strcmp(o.potential_coordinates,'space_charge')
    phi_laplace=m.K\(m.bc*(run.V0/m.voltage_scale));
end
pieces=struct([]);events=struct([]);totals=struct('nsteps',0,'nfailed',0,'nfevals',0,'npds',0,'ndecomps',0,'nsolves',0);
last_y=y0;last_t=start_us;last_safe_y=y0;last_safe_t=start_us;
last_internal_y=y0;last_safe_internal_y=y0;initial_coordinate_roundoff=0;
stop_reason='endpoint';failure=[];initial_projection=[];stats_complete=true;
history_buffer_boundaries=0;max_steps_in_returned_piece=0;
history_restart_reports=struct([]);restart_initialization_reports=struct([]);
next_initial_slope=[];next_restart_report=[];offset=start_us;
if ~valid_guard(y0)
    stop_reason='initial_state_numerical_guard';out=finish();return
end
if o.initial_projection_done
    assert(all(y0(1:4*n)>=0),'An allegedly projected initial state is negative.');
else
    [last_y,ledger,initial_projection]=project_iv_state(start_us,y0,m,run,ledger);
    if any(y0(1:4*n)<0),append_event(start_us,y0,last_y,initial_projection,0,'initial_projection');end
end
last_internal_y=to_internal(last_y);coordinate_initial=to_physical(last_internal_y);
initial_coordinate_roundoff=max(abs(coordinate_initial-last_y));last_y=coordinate_initial;
% This option controls the initial entry only. True also applies to a new
% voltage whose point-age is reset to zero. Genuine cold starts set false.
% Every later projection/storage restart always receives a checked slope.
if o.consistent_initialization
    try
        [last_internal_y,next_initial_slope,entry_report]=prepare_consistent_restart(start_us,last_internal_y,'checkpoint_entry');
        entry_report.accepted_step_ordinal=0;append_restart(entry_report);
        next_restart_report=entry_report;last_y=to_physical(last_internal_y);
    catch err
        stop_reason='restart_initialization_failed';
        failure=struct('identifier',err.identifier,'message',getReport(err,'extended','hyperlinks','off'));
        out=finish();return
    end
end
last_safe_y=last_y;last_safe_internal_y=last_internal_y;
if notify_state(last_t,last_y,'initial_right',0,0,false,last_internal_y)
    stop_reason='external_stop';out=finish();return
end
while last_t<end_us
    if numel(pieces)>=o.max_pieces,stop_reason='piece_resource_limit';break;end
    if numel(events)>=o.max_projection_events,stop_reason='projection_resource_limit';break;end
    if ordinal>=o.max_accepted_steps,stop_reason='step_resource_limit';break;end
    if toc(timer)>=o.wall_budget_s,stop_reason='wall_resource_limit';break;end
    offset=last_t;input_y=last_y;input_internal_y=last_internal_y;input_ledger=ledger;
    input_initial_slope=next_initial_slope;input_restart_report=next_restart_report;
    next_initial_slope=[];next_restart_report=[];
    % Release the previous returned dense history before allocating another.
    % keep_solver_pieces=true is an explicit diagnostic-only retention mode.
    sol=[];piece=[];
    callback_count=0;previous_tau=0;requested_tau=NaN;requested_y=[];
    callback_reason='';pending_after_projection='';last_callback=[];
    opts=odeset('RelTol',settings.RelTol,'AbsTol', ...
        [ones(n,1)*settings.ElectronAbsTol_cm3/m.density_scale; ...
         ones(3*n,1)*settings.DensityAbsTol_cm3/m.density_scale; ...
         ones(n,1)*1e-8;ones(3*n,1)*settings.PhotoAbsTol_normalized;1e-10], ...
        'Mass',m.Mass,'MStateDependence','none','MassSingular','yes', ...
        'Jacobian',@(tau,z)radial_jacobian(offset+tau,to_physical(z),m,run), ...
        'MaxStep',settings.MaxStep_us,'InitialStep',min(1e-8,end_us-offset), ...
        'Refine',1,'OutputFcn',@accepted_callback,'Stats',o.solver_stats_display);
    if ~isempty(input_initial_slope)
        % A verified consistent slope makes ode15s check M*yp=f directly,
        % avoiding daeic12's unscaled condition-estimate heuristic. Neither
        % the physical equations nor the native consistency gate is changed.
        opts=odeset(opts,'InitialSlope',input_initial_slope);
    end
    lastwarn('');
    try
        sol=ode15s(@internal_rhs,[0,end_us-offset],input_internal_y,opts);
        [warning_message,warning_id]=lastwarn;
    catch err
        % No returned solver object means no verified accepted endpoint to
        % project. Preserve the complete chunk input and its ledger.
        last_y=input_y;last_internal_y=input_internal_y;last_t=offset;ledger=input_ledger;
        stats_complete=false;
        stop_reason='solver_exception';failure=struct('identifier',err.identifier, ...
            'message',getReport(err,'extended','hyperlinks','off'),'last_callback',last_callback, ...
            'solver_statistics_available',false);
        break
    end
    chunk_stats=sol.stats;actual_steps=chunk_stats.nsteps;actual_tau=sol.x(end);
    max_steps_in_returned_piece=max(max_steps_in_returned_piece,actual_steps);
    % Include failed attempts even when the chunk returned zero accepted steps.
    names=fieldnames(totals);
    for j=1:numel(names),if isfield(sol.stats,names{j}),totals.(names{j})=totals.(names{j})+sol.stats.(names{j});end;end
    if actual_steps==0||numel(sol.x)<2||actual_tau<=0
        last_y=input_y;last_internal_y=input_internal_y;last_t=offset;ledger=input_ledger;
        stop_reason='solver_returned_no_accepted_step';
        failure=struct('warning_id',warning_id,'warning',warning_message, ...
            'solver_returned_initial_state',to_physical(sol.y(:,end)), ...
            'solver_returned_initial_internal_state',sol.y(:,end),'input_state_retained',true, ...
            'initial_consistency_trial_is_not_accepted',true,'stats',sol.stats);
        break
    end
    new_t=offset+actual_tau;
    if new_t<=offset
        last_y=input_y;last_internal_y=input_internal_y;last_t=offset;ledger=input_ledger;
        stop_reason='physical_time_resolution_limit';
        failure=struct('offset_us',offset,'local_tau_us',actual_tau,'stats',sol.stats);break
    end
    returned_internal_y=sol.y(:,end);returned_y=to_physical(returned_internal_y);
    mesh_count=numel(sol.x)-1;
    callback_matches=callback_count==actual_steps&&mesh_count==actual_steps;
    if ~isempty(last_callback)
        callback_matches=callback_matches&&isequal(last_callback.local_tau_us,actual_tau)&& ...
            isequaln(last_callback.y,returned_y)&&isequaln(last_callback.internal_y,returned_internal_y);
    else,callback_matches=false;
    end
    if ~isnan(requested_tau)
        callback_matches=callback_matches&&isequal(actual_tau,requested_tau)&&isequaln(returned_y,requested_y);
    end
    piece=struct('offset_us',offset,'end_us',new_t,'sol',[],'input_y',input_y, ...
        'raw_endpoint_y',returned_y,'raw_endpoint_t_us',new_t, ...
        'physical_boundary_integral_input',input_y(end), ...
        'accepted_steps',actual_steps,'cumulative_step_start',ordinal, ...
        'callback_endpoint_verified',callback_matches,'callback_stop_reason',callback_reason, ...
        'warning_id',warning_id,'warning',warning_message, ...
        'initial_solver_state_max_difference',max(abs(to_physical(sol.y(:,1))-input_y)), ...
        'initial_solver_internal_state_max_difference',max(abs(sol.y(:,1)-input_internal_y)), ...
        'solver_potential_coordinates',o.potential_coordinates, ...
        'solver_stats',chunk_stats,'max_steps_per_piece',o.max_steps_per_piece, ...
        'consistent_initial_slope_supplied',~isempty(input_initial_slope), ...
        'restart_initialization',input_restart_report, ...
        'projection_ledger_at_input',input_ledger);
    if o.keep_solver_pieces
        piece.sol=sol;
    else
        % Production streams accepted samples via on_state. Do not accumulate
        % thousands of dense solver histories or full endpoint vectors here.
        piece.input_y=[];piece.raw_endpoint_y=[];
    end
    if isempty(pieces),pieces=piece;else,pieces(end+1)=piece;end %#ok<AGROW>
    % sol has served its verification purpose. In production, no dense
    % history or full endpoint vector is retained in the lightweight audit.
    sol=[];piece=[];
    if ~callback_matches
        % A callback/returned-mesh mismatch is not a committable prefix. Keep
        % its raw piece as evidence, but roll back the public state/ledger and
        % step counters atomically so a caller cannot checkpoint this chunk.
        last_y=input_y;last_internal_y=input_internal_y;last_t=offset;ledger=input_ledger;
        for j=1:numel(names),if isfield(chunk_stats,names{j}),totals.(names{j})=totals.(names{j})-chunk_stats.(names{j});end;end
        stop_reason='accepted_endpoint_verification_failed';
        failure=struct('returned_solver_stats',chunk_stats,'uncommitted_local_end_us',actual_tau, ...
            'callback_count',callback_count,'mesh_count',mesh_count,'input_state_retained',true);
        break
    end
    ordinal=ordinal+actual_steps;last_y=returned_y;last_internal_y=returned_internal_y;last_t=new_t;
    if ~valid_guard(last_y),stop_reason='numerical_guard';break;end
    if any(last_y(1:4*n)<0)
        left=last_y;
        try
            [right,new_ledger,P]=project_iv_state(last_t,left,m,run,ledger);
        catch err
            stop_reason='projection_failed';failure=struct('identifier',err.identifier, ...
                'message',getReport(err,'extended','hyperlinks','off'));break
        end
        assert(all(isfinite(right))&&all(right(1:4*n)>=0)&&isequal(right(end),left(end)), ...
            'Projection violated state or physical-boundary invariants.');
        ledger=new_ledger;helper_right=right;last_internal_y=to_internal(right);right=to_physical(last_internal_y);
        P.coordinate_roundoff_physical_phi_max=max(abs(right(ip)-helper_right(ip)));
        P.algebraic_diagnostic_state='Helper physical state before coordinate roundoff remapping; species and boundary integral are unchanged by remapping.';
        last_y=right;last_safe_y=right;last_safe_internal_y=last_internal_y;last_safe_t=last_t;
        append_event(last_t,left,right,P,ordinal,'accepted_endpoint_projection');
        external=notify_state(last_t,right,'projected_right',ordinal,0,false,last_internal_y);
        if external&&isempty(pending_after_projection),pending_after_projection='external_stop';end
        if last_t<end_us&&isempty(pending_after_projection)
            try
                [restart_z,next_initial_slope,projection_restart_report]=prepare_consistent_restart(last_t,last_internal_y,'post_projection');
                projection_restart_report.accepted_step_ordinal=ordinal;append_restart(projection_restart_report);
                next_restart_report=projection_restart_report;
                last_internal_y=restart_z;last_y=to_physical(restart_z);
                last_safe_y=last_y;last_safe_internal_y=last_internal_y;last_safe_t=last_t;
            catch err
                stop_reason='restart_initialization_failed';
                failure=struct('identifier',err.identifier,'message',getReport(err,'extended','hyperlinks','off'));
                break
            end
        end
    else
        last_safe_y=last_y;last_safe_internal_y=last_internal_y;last_safe_t=last_t;
    end
    if strcmp(callback_reason,'history_buffer_boundary')&&last_t<end_us
        % Only artificial storage boundaries need this restart preparation.
        % Accepted negative-state projection keeps its separate existing path.
        try
            [restart_z,next_initial_slope,restart_report]=prepare_consistent_restart(last_t,last_internal_y,'history_buffer');
        catch err
            stop_reason='history_restart_initialization_failed';
            failure=struct('identifier',err.identifier,'message',getReport(err,'extended','hyperlinks','off'));
            break
        end
        restart_report.accepted_step_ordinal=ordinal;
        next_restart_report=restart_report;
        append_restart(restart_report);
        last_internal_y=restart_z;last_y=to_physical(restart_z);
        last_safe_y=last_y;last_safe_internal_y=last_internal_y;last_safe_t=last_t;
    end
    % Only returned-mesh-verified, guard-valid, nonnegative right endpoints
    % may be durably checkpointed by this notification. Projection has already
    % updated its separate ledger; it did not alter the boundary accumulator.
    verified_external=notify_state(last_t,last_y,'chunk_verified',ordinal,0,false,last_internal_y);
    if verified_external&&isempty(pending_after_projection)&& ...
            ~any(strcmp(callback_reason,{'wall_resource_limit','step_resource_limit'}))
        pending_after_projection='external_stop';
    end
    if ~isempty(pending_after_projection),stop_reason=pending_after_projection;break;end
    if strcmp(callback_reason,'numerical_guard'),stop_reason='numerical_guard';break;end
    if any(strcmp(callback_reason,{'external_stop','wall_resource_limit','step_resource_limit'}))
        stop_reason=callback_reason;break
    end
    if last_t>=end_us,stop_reason='endpoint';break;end
    if strcmp(callback_reason,'history_buffer_boundary')
        history_buffer_boundaries=history_buffer_boundaries+1;
        continue
    end
    if isempty(callback_reason)
        % ode15s may return a genuine accepted prefix with a minimum-step
        % warning. Keep it, but do not disguise it as a projection restart.
        stop_reason='solver_stopped_before_endpoint';break
    end
    if ~strcmp(callback_reason,'negative_accepted_state')
        stop_reason='unexpected_solver_stop';break
    end
end
out=finish();

    function yes=valid_guard(y)
        d=y(1:4*n)*m.density_scale;
        yes=all(isfinite(y))&&all(d>=-100)&&all(d<=2.45e19);
    end
    function z=to_internal(y)
        z=y;
        if ~isempty(phi_laplace)
            % Compute the small charge potential directly, never subtract two
            % nearly equal physical potentials to construct this coordinate.
            charge=y(n+(1:n))-y(1:n)-y(2*n+(1:n));
            rho=m.volume_cm2_per_rad*(m.e/m.eps0*m.density_scale/m.voltage_scale).*charge;
            z(ip)=m.K\rho;
        end
    end
    function y=to_physical(z)
        y=z;if ~isempty(phi_laplace),y(ip)=phi_laplace+z(ip);end
    end
    function f=internal_rhs(tau,z)
        physical=to_physical(z);
        f=radial_rhs(offset+tau,physical,m,run);
        if ~isempty(phi_laplace)
            charge=z(n+(1:n))-z(1:n)-z(2*n+(1:n));
            rho=m.volume_cm2_per_rad*(m.e/m.eps0*m.density_scale/m.voltage_scale).*charge;
            % Algebraically identical Poisson constraint, with the fixed DC
            % Laplace field removed before residual evaluation. Other rows
            % are the original RHS, and dphi/du=I leaves the Jacobian intact.
            f(ip)=(rho-m.K*z(ip))./full(diag(m.K));
        end
    end
    function [z,slope,R]=prepare_consistent_restart(t,z,kind)
        % Fixed-voltage index-one tangent: differential rows have unit mass;
        % algebraic tangent follows Jaa*ya' = -Jad*yd'. No state projection,
        % no change to species, boundary outflow, or the projection ledger.
        before_z=z;before_y=to_physical(z);before_ledger=ledger;
        id=[1:4*n,8*n+1];ia=4*n+1:8*n;mass_diag=full(diag(m.Mass));
        assert(all(mass_diag(id)~=0)&&all(mass_diag(ia)==0),'Unexpected mass partition.');
        f=internal_rhs(t-offset,z);native_before=norm(f(ia));
        yd=f(id)./mass_diag(id);md=zeros(nv,1);md(id)=mass_diag(id).*yd;
        native_limit_before=1e-3*settings.RelTol*max(norm(md),norm(f));
        reconstructed=false;
        if native_before>native_limit_before
            % Reconstruct only algebraic unknowns when the native residual
            % criterion is not already met by the returned accepted state.
            charge=z(n+(1:n))-z(1:n)-z(2*n+(1:n));
            rho=m.volume_cm2_per_rad*(m.e/m.eps0*m.density_scale/m.voltage_scale).*charge;
            if isempty(phi_laplace),z(ip)=m.K\(m.bc*(run.V0/m.voltage_scale)+rho);
            else,z(ip)=m.K\rho;end
            physical=to_physical(z);E=radial_field(m,physical(ip),run.V0/m.voltage_scale);
            c=rebuild_reaction_coefficients(max(abs(E.cell),1e-12),m.A8_mode);
            photo_rhs=m.photo_yield*m.time_scale_s*c.alpha_cm1.*c.speed_e_cm_s.*z(1:n);
            q=zeros(n,3);
            for jj=1:3,q(:,jj)=m.H{jj}\(m.Apo22(jj)*m.volume_cm2_per_rad.*photo_rhs);end
            z(5*n+1:8*n)=q(:);reconstructed=true;
            f=internal_rhs(t-offset,z);yd=f(id)./mass_diag(id);
        end
        J=radial_jacobian(t,to_physical(z),m,run);
        A=J(ia,ia);forcing=J(ia,id)*yd;
        ya=-(A\forcing);slope=zeros(nv,1);slope(id)=yd;slope(ia)=ya;
        native_defect=norm(m.Mass*slope-f);
        native_limit=1e-3*settings.RelTol*max(norm(m.Mass*slope),norm(f));
        tangent_defect=norm(A*ya+forcing);
        tangent_limit=1e-3*settings.RelTol*max(norm(A*ya),norm(forcing));
        assert(all(isfinite(z))&&all(isfinite(slope))&&native_defect<=native_limit, ...
            'IVHistory:InconsistentSlope','History restart fails native ode15s InitialSlope consistency threshold.');
        assert(tangent_defect<=tangent_limit, ...
            'IVHistory:InconsistentTangent','History restart fails fixed-voltage algebraic tangent check.');
        physical=to_physical(z);
        assert(isequal(z(id),before_z(id))&&isequal(ledger,before_ledger), ...
            'IVHistory:DifferentialStateChanged','History preparation changed physical species/boundary/ledger.');
        R=struct('time_us',t,'accepted_step_ordinal',NaN,'kind',kind,'passed',true, ...
            'method','Original analytic J and mass partition: yd=f_diff; Jaa*ya=-Jad*yd.', ...
            'native_ode15s_check','norm(M*slope-f) <= 1e-3*RelTol*max(norm(M*slope),norm(f))', ...
            'native_residual_before',native_before,'native_limit_before',native_limit_before, ...
            'native_residual_after',native_defect,'native_limit_after',native_limit, ...
            'tangent_residual',tangent_defect,'tangent_limit',tangent_limit, ...
            'algebraic_state_reconstructed',reconstructed, ...
            'physical_phi_max_abs_correction_normalized',max(abs(physical(ip)-before_y(ip))), ...
            'photo_max_abs_correction_normalized',max(abs(z(5*n+1:8*n)-before_z(5*n+1:8*n))), ...
            'species_and_boundary_exactly_preserved',true,'projection_ledger_exactly_preserved',true, ...
            'counts_as_density_projection',false,'counts_as_accepted_step',false, ...
            'extra_rhs_evaluations',1+double(reconstructed),'extra_jacobian_evaluations',1);
    end
    function append_restart(R)
        if isempty(restart_initialization_reports),restart_initialization_reports=R;
        else,restart_initialization_reports(end+1)=R;end %#ok<AGROW>
        if strcmp(R.kind,'history_buffer')
            if isempty(history_restart_reports),history_restart_reports=R;
            else,history_restart_reports(end+1)=R;end %#ok<AGROW>
        end
    end
    function stop=accepted_callback(t,y,flag)
        stop=0;if ~isempty(flag),return;end
        assert(numel(t)==1&&size(y,2)==1,'Refine=1 callback must represent one accepted state.');
        tau=t(end);if tau<=0,return;end
        dt=tau-previous_tau;assert(dt>0,'Non-increasing accepted local time.');
        previous_tau=tau;callback_count=callback_count+1;
        internal_y=y(:,end);y=to_physical(internal_y);isneg=any(y(1:4*n)<0);physical_t=offset+tau;
        last_callback=struct('local_tau_us',tau,'physical_time_us',physical_t,'y',y, ...
            'internal_y',internal_y,'dt_us',dt);
        if ~valid_guard(y)
            callback_reason='numerical_guard';stop=1;
        else
            external=notify_state(physical_t,y,'accepted_left',ordinal+callback_count,dt,isneg,internal_y);
            pending='';
            if external,pending='external_stop';
            elseif toc(timer)>=o.wall_budget_s,pending='wall_resource_limit';
            elseif ordinal+callback_count>=o.max_accepted_steps,pending='step_resource_limit';end
            if isneg
                callback_reason='negative_accepted_state';pending_after_projection=pending;stop=1;
            elseif ~isempty(pending),callback_reason=pending;stop=1;
            elseif physical_t<end_us&&callback_count>=o.max_steps_per_piece
                callback_reason='history_buffer_boundary';stop=1;
            end
        end
        if stop,requested_tau=tau;requested_y=y;end
    end
    function stop=notify_state(t,y,side,step,dt,isneg,internal_y)
        stop=false;if isempty(o.on_state),return;end
        meta=struct('side',side,'accepted_step_ordinal',step,'dt_us',dt, ...
            'is_negative',isneg,'projection_ledger',ledger,'wall_s',toc(timer), ...
            'potential_coordinates',o.potential_coordinates, ...
            'internal_potential_normalized',internal_y(ip),'phi_laplace_normalized',phi_laplace, ...
            'projection_is_not_an_accepted_step',~strcmp(side,'accepted_left'), ...
            'is_verified_endpoint',strcmp(side,'chunk_verified'), ...
            'piece_index',numel(pieces),'max_steps_per_piece',o.max_steps_per_piece, ...
            'history_restart_initialization',next_restart_report);
        stop=o.on_state(t,y,meta);
        assert(islogical(stop)&&isscalar(stop),'on_state must return one logical stop flag.');
    end
    function append_event(t,left,right,P,step,kind)
        ev=struct('time_us',t,'accepted_step_ordinal',step,'kind',kind, ...
            'left_y',left,'right_y',right,'projection_report',P,'projection_ledger_after',ledger);
        if ~o.keep_projection_states,ev.left_y=[];ev.right_y=[];end
        if isempty(events),events=ev;else,events(end+1)=ev;end
    end
    function result=finish()
        finite=all(isfinite(last_y));nonnegative=finite&&all(last_y(1:4*n)>=0);
        result=struct('completed',strcmp(stop_reason,'endpoint')&&last_t>=end_us&&nonnegative, ...
            'stop_reason',stop_reason,'start_us',start_us,'target_us',end_us, ...
            'last_t_us',last_t,'last_y',last_y,'last_state_nonnegative',nonnegative, ...
            'last_internal_y',last_internal_y,'last_safe_internal_y',last_safe_internal_y, ...
            'potential_coordinates',o.potential_coordinates,'phi_laplace_normalized',phi_laplace, ...
            'initial_coordinate_roundoff_physical_state_max',initial_coordinate_roundoff, ...
            'last_state_passes_guard',valid_guard(last_y), ...
            'last_safe_t_us',last_safe_t,'last_safe_y',last_safe_y, ...
            'pieces',pieces,'projection_events',events,'projection_ledger',ledger, ...
            'initial_projection_report',initial_projection,'solver_stats',totals, ...
            'solver_stats_complete',stats_complete, ...
            'accepted_steps',ordinal,'projection_events_this_call',numel(events), ...
            'history_buffer_boundaries',history_buffer_boundaries, ...
            'max_steps_in_returned_piece',max_steps_in_returned_piece, ...
            'history_restart_reports',history_restart_reports, ...
            'restart_initialization_reports',restart_initialization_reports, ...
            'wall_seconds',toc(timer),'failure',failure, ...
            'time_semantics','Each piece uses local solver time; physical time = piece.offset_us + sol.x.', ...
            'state_semantics','Projection is a separate accepted-time left/right jump, not a new accepted step.', ...
            'coordinate_error_weights','Tolerance numbers are unchanged. In space_charge mode the potential relative-error weight refers to u, not phi; this changes and generally tightens its effective weight near the Laplace solution.', ...
            'history_buffer_semantics','max_steps_per_piece bounds one returned ode15s dense history. A verified nonnegative endpoint restarts BDF at local time zero without projection; multistep history is reinitialized, so numerical trajectories can differ within their tested error envelope.', ...
            'settings',settings,'options',rmfield(o,'on_state'));
    end
end

function o=defaults(options)
o=struct('projection_ledger',struct(),'on_state',[], ...
    'initial_projection_done',false,'consistent_initialization',false,'wall_budget_s',1800, ...
    'max_accepted_steps',1e6,'max_steps_per_piece',2000,'max_pieces',10000,'max_projection_events',10000, ...
    'keep_solver_pieces',true,'keep_projection_states',false, ...
    'solver_stats_display','off','potential_coordinates','physical');
names=fieldnames(options);
for j=1:numel(names),assert(isfield(o,names{j}),'Unknown projected engine option: %s',names{j});o.(names{j})=options.(names{j});end
assert(o.wall_budget_s>0&&o.max_accepted_steps>0&&o.max_pieces>0&&o.max_projection_events>0);
assert(islogical(o.consistent_initialization)&&isscalar(o.consistent_initialization), ...
    'consistent_initialization must be one logical flag.');
assert(isnumeric(o.max_steps_per_piece)&&isscalar(o.max_steps_per_piece)&& ...
    isreal(o.max_steps_per_piece)&&o.max_steps_per_piece>=1&& ...
    (isinf(o.max_steps_per_piece)||o.max_steps_per_piece==floor(o.max_steps_per_piece)), ...
    'max_steps_per_piece must be a positive integer or Inf.');
assert(any(strcmp(o.potential_coordinates,{'physical','space_charge'})), 'Unknown potential coordinates.');
end
