function [result,Bout]=run_projected_dc_segment(dest,B,C,target,wall_budget_s)
% Independent fixed-voltage segment. Complete physical state and ledger carry over.
assert(~isfolder(dest),'Existing output must not be overwritten.');mkdir(dest);
[~,name]=fileparts(dest);m=B.m;run=B.run;settings=B.settings;point_origin=B.point_origin;
source_qualified=isfield(point_origin,'source_qualified') && isequal(point_origin.source_qualified,true);
assert(any(C.voltages_V==run.V0) && run.ramp_kV_us==0 && isequaln(settings,C.settings));
assert(target>B.last_t && point_origin.negative_density_projection);
source='qualified_voltage_continuation_or_same_voltage_complete_segment';
save(fullfile(dest,'configuration.mat'),'m','run','settings','point_origin','source','C');
last_y=B.last_y;last_t=B.last_t;start_us=B.last_t;projection_ledger=B.projection_ledger;
potential_coordinates='space_charge';
restart_initialization_report=[];
phi_laplace_normalized=m.K\(m.bc*(run.V0/m.voltage_scale));
dd0=reshape(last_y(1:4*m.nr),m.nr,4);
internal_potential_normalized=m.K\(m.volume_cm2_per_rad*(m.e/m.eps0*m.density_scale/m.voltage_scale).*(dd0(:,2)-dd0(:,1)-dd0(:,3)));
initial_y=last_y;initial_projection_ledger=projection_ledger;
save(fullfile(dest,'initial_state.mat'),'m','run','initial_y','initial_projection_ledger','point_origin');
timer=tic;lastlog=-inf;lastsave=-inf;nextframe=start_us;
frame_times=zeros(1,0);frame_y=zeros(numel(last_y),0);frame_ledgers=zeros(1,0);
stream=fullfile(dest,'callback_scalars.csv');f=fopen(stream,'w');assert(f>=0);
cleanup=onCleanup(@()close_if_open(f));
fprintf(f,'time_us,accepted_step_ordinal,side,dt_us,I_A_m,Ie_A_m,Ip_A_m,In_A_m,V_V,Qgas_C_m,Qboundary_C_m,Qprojection_C_m,Qcorrected_defect_C_m,min_ne_cm3,min_np_cm3,min_nn_cm3,min_nm_cm3,max_ne_cm3,max_np_cm3,max_nn_cm3,max_nm_cm3,Emax_V_cm,projection_events,wall_s\n');
options=struct('projection_ledger',projection_ledger,'initial_projection_done',true,...
    'on_state',@record_state,'wall_budget_s',wall_budget_s,'max_accepted_steps',1e6,...
    'max_pieces',100000,'max_projection_events',100000,'max_steps_per_piece',2000,'keep_solver_pieces',false,'keep_projection_states',false,...
    'potential_coordinates','space_charge','consistent_initialization',true);
try
    fprintf('MONITOR_RUN_START active_run=%s voltage_V=%.12g start_us=%.12g target_us=%.12g\n',name,run.V0,start_us,target);
    integration=integrate_projected_iv(m,run,last_y,start_us,target,settings,options);
    fclose(f);f=-1;clear cleanup;
    last_y=integration.last_y;last_t=integration.last_t_us;projection_ledger=integration.projection_ledger;
    phi_laplace_normalized=integration.phi_laplace_normalized;
    internal_potential_normalized=integration.last_internal_y(4*m.nr+(1:m.nr));
    % The raw callback stream stays intact. Only verified returned solver
    % prefixes enter the final accepted/projection history.
    T=readtable(stream,'TextType','string');
    T=T(T.time_us<=last_t & T.accepted_step_ordinal<=integration.accepted_steps,:);
    if ~integration.last_state_nonnegative || ~integration.last_state_passes_guard
        save(fullfile(dest,'raw_terminal_state.mat'),'last_y','last_t','integration','-v7.3');
        last_y=integration.last_safe_y;last_t=integration.last_safe_t_us;
        internal_potential_normalized=integration.last_safe_internal_y(4*m.nr+(1:m.nr));
        T=T(T.time_us<=last_t,:);
    end
    % Preserve the already verified double timestamps and scalar values.
    % writetable's default decimal formatting can merge distinct late-time
    % accepted samples after the in-memory unique/monotonicity check.
    write_projected_scalar_table17g(T,fullfile(dest,'state_scalars.csv'));
    % Strictly increasing last/right state at each actual time for current assessment.
    [~,right_ix]=unique(T.time_us,'last');H=T(sort(right_ix),:);
    assert(all(diff(H.time_us)>0));
    write_projected_scalar_table17g(H,fullfile(dest,'solver_scalar_history.csv'));
    A=T(T.side=="accepted_left",:);write_projected_scalar_table17g(A,fullfile(dest,'accepted_scalars.csv'));
    assert(height(A)<=integration.accepted_steps,'More accepted records than returned solver steps.');
    keep=frame_times<=last_t;frame_times=frame_times(keep);frame_y=frame_y(:,keep);frame_ledgers=frame_ledgers(keep);
    save_frame(last_t,last_y,projection_ledger);
    sol=struct('x',frame_times,'y',frame_y,'projection_charge_normalized',frame_ledgers,...
        'interpolation','none: nonnegative accepted or projected-right states; never interpolate over projection jumps');
    [~,d]=radial_rhs(last_t,last_y,m,run);
    factor=m.e*m.density_scale*100;
    corrected=d.charge_balance_normalized-projection_ledger.cumulative_projection_charge_normalized-...
        projection_ledger.initial_charge_invariant_normalized;
    result=struct('completed',integration.completed,'stop_reason',integration.stop_reason,'time_us',last_t,...
        'target_us',target,'start_us',start_us,'voltage_V',run.V0,'wall_seconds',toc(timer),'scan_elapsed_origin_us',point_origin.scan_elapsed_start_us,...
        'source_qualified',source_qualified,'background_qualified',false,'background_assessment','Controller assesses complete same-voltage history after this segment',...
        'negative_density_clipping',true,'potential_coordinates',potential_coordinates,...
        'potential_relative_error_weight_changed',true,'new_seed_added',false,'continuous_source_added',false,...
        'solver_stats',integration.solver_stats,'accepted_steps',integration.accepted_steps,...
        'projection_events_this_call',integration.projection_events_this_call,'projection_ledger',projection_ledger,...
        'history_buffer_boundaries',integration.history_buffer_boundaries,'max_steps_in_returned_piece',integration.max_steps_in_returned_piece,...
        'corrected_charge_defect_C_m',corrected*factor,'diagnostics',d,'saved_frames',numel(frame_times),...
        'accepted_csv_rows',height(A),'all_returned_steps_recorded',height(A)==integration.accepted_steps,'negative_density_projection',true,...
        'failure',integration.failure,'further_voltage_steps_started',false);
    save(fullfile(dest,'solution.mat'),'sol','m','run','settings','point_origin','result','-v7.3');
    save(fullfile(dest,'integration_audit.mat'),'integration','-v7.3');
    checkpoint_verified=true;save_checkpoint('checkpoint.mat');
    write_reactor_json(fullfile(dest,'projection_ledger.json'),projection_ledger);
    write_reactor_json(fullfile(dest,'result.json'),result);
    write_reactor_json(fullfile(dest,'progress.json'),result);
    write_reactor_json(fullfile(dest,'frames_manifest.json'),struct('times_us',frame_times,'count',numel(frame_times),...
        'path','solution.mat','sampling','First nonnegative accepted/projected state at or after each output target, plus exact terminal state'));
    Bout=load(fullfile(dest,'checkpoint.mat'));
    fprintf('DIRECT_DC_SEGMENT_RESULT %s\n',jsonencode(result));
catch err
    close_if_open(f);f=-1;
    error_text=getReport(err,'extended','hyperlinks','off');
    fid=fopen(fullfile(dest,'failure.txt'),'w');fprintf(fid,'%s',error_text);fclose(fid);
    rethrow(err);
end

    function stop=record_state(t,y,meta)
        stop=false;L=meta.projection_ledger;
        if strcmp(meta.side,'initial_right') && ~isempty(meta.history_restart_initialization)
            fid=fopen(fullfile(dest,'restart_initialization_history.jsonl'),'a');
            fprintf(fid,'%s\n',jsonencode(meta.history_restart_initialization));fclose(fid);
        end
        dd=reshape(y(1:4*m.nr),m.nr,4)*m.density_scale;
        E=radial_field(m,y(4*m.nr+1:5*m.nr),run.V0/m.voltage_scale);
        drift=[-m.mu(1)*E.cell,m.mu(2)*E.cell,-m.mu(3)*E.cell];
        components=m.e*2*pi/log(m.r2_cm/m.r1_cm)*sum(m.volume_cm2_per_rad.*dd(:,1:3).*drift.*[-1,1,-1]./m.r_cm,1)*100;
        factor=m.e*m.density_scale*100;
        Q=2*pi*100*m.e*sum(m.volume_cm2_per_rad.*(dd(:,2)-dd(:,1)-dd(:,3)));
        correction=L.cumulative_projection_charge_C_m;boundary=y(end)*factor;
        defect=Q+boundary-correction-L.initial_charge_invariant_normalized*factor;
        fprintf(f,'%.17g,%d,%s,%.17g',t,meta.accepted_step_ordinal,meta.side,meta.dt_us);
        values=[sum(components),components,run.V0,Q,boundary,correction,defect,min(dd,[],1),max(dd,[],1),max(abs(E.cell)),L.projection_events,toc(timer)];
        fprintf(f,',%.17g',values);fprintf(f,'\n');
        legal=all(dd>=0,'all');
        overwrite_right=strcmp(meta.side,'chunk_verified') && ~isempty(frame_times) && frame_times(end)==t;
        if legal && (t>=nextframe || strcmp(meta.side,'initial_right') || overwrite_right)
            save_frame(t,y,L);nextframe=(floor(t/settings.OutputStep_us)+1)*settings.OutputStep_us;
        end
        if toc(timer)-lastlog>=15 || t>=target
            P=struct('time_us',t,'target_us',target,'voltage_V',run.V0,'wall_s',toc(timer),...
                'current_A_m',sum(components),'current_components_A_m',components,'max_E_V_cm',max(abs(E.cell)),...
                'min_density_cm3',min(dd,[],1),'max_density_cm3',max(dd,[],1),'state_side',meta.side,...
                'accepted_step_ordinal',meta.accepted_step_ordinal,'last_dt_us',meta.dt_us,...
                'projection_events',L.projection_events,'projection_charge_C_m',correction,...
                'corrected_charge_defect_C_m',defect,'source_qualified',source_qualified,'background_qualified',false,...
                'state_verification','OutputFcn accepted-step callback; full returned-prefix verification occurs at chunk return');
            write_reactor_json(fullfile(dest,'progress.json'),P);
            fid=fopen(fullfile(dest,'progress_history.jsonl'),'a');fprintf(fid,'%s\n',jsonencode(P));fclose(fid);
            fprintf('IV_PROJECTED_PROGRESS time_us=%.12g wall_s=%.3f step=%d projections=%d I_A_m=%.12g\n',t,toc(timer),meta.accepted_step_ordinal,L.projection_events,sum(components));
            lastlog=toc(timer);
        end
        if legal && strcmp(meta.side,'chunk_verified')
            last_y=y;last_t=t;projection_ledger=L;checkpoint_verified=true;
            restart_initialization_report=meta.history_restart_initialization;
            if ~isempty(restart_initialization_report)
                fid=fopen(fullfile(dest,'restart_initialization_history.jsonl'),'a');
                fprintf(fid,'%s\n',jsonencode(restart_initialization_report));fclose(fid);
            end
            internal_potential_normalized=meta.internal_potential_normalized;
            phi_laplace_normalized=meta.phi_laplace_normalized;
            save_checkpoint('verified_live_checkpoint.mat');
        end
        if legal && toc(timer)-lastsave>=60
            last_y=y;last_t=t;projection_ledger=L;checkpoint_verified=~strcmp(meta.side,'accepted_left');
            restart_initialization_report=meta.history_restart_initialization;
            internal_potential_normalized=meta.internal_potential_normalized;
            phi_laplace_normalized=meta.phi_laplace_normalized;
            save_checkpoint('live_callback_checkpoint.mat');lastsave=toc(timer);
        end
    end
    function save_frame(t,y,L)
        if ~isempty(frame_times) && frame_times(end)==t
            frame_y(:,end)=y;frame_ledgers(end)=L.cumulative_projection_charge_normalized;
        else
            frame_times(end+1)=t;frame_y(:,end+1)=y;frame_ledgers(end+1)=L.cumulative_projection_charge_normalized;
        end
    end
    function save_checkpoint(filename)
        tmp=fullfile(dest,[filename,'.tmp.mat']);
        save(tmp,'m','run','last_y','last_t','settings','point_origin','projection_ledger','checkpoint_verified',...
            'restart_initialization_report',...
            'potential_coordinates','internal_potential_normalized','phi_laplace_normalized','-v7.3');
        [ok,msg]=movefile(tmp,fullfile(dest,filename),'f');assert(ok,msg);
    end
end
function close_if_open(f)
% Explicit normal close may already have happened; avoid the removed fopen all API.
if f>=0
    try,fclose(f);catch,end
end
end
