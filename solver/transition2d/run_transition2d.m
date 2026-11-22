function result=run_transition2d(radial_checkpoint,out_dir,overrides)
%RUN_TRANSITION2D Explicit 2D four-species drift-reaction-Poisson ramp.
% A new output directory is required for every ramp or restart. No process is
% launched by this function. See README for baseline qualification limits.
if nargin<3, overrides=struct(); end
here=fileparts(mfilename('fullpath')); rebuild=fileparts(here);
addpath(rebuild,fullfile(rebuild,'transport2d'),fullfile(rebuild,'fields2d'), ...
    fullfile(rebuild,'coaxial2016'));
assert(exist('fields2d_initialize','file')==2,'fields2d module is not on the MATLAB path.');
cfg=transition_defaults(overrides);
if isfolder(out_dir)
    existing=dir(out_dir); existing=existing(~[existing.isdir]);
    assert(isempty(existing),'Use a fresh output directory; existing files are never overwritten.');
else
    mkdir(out_dir);
end
if isempty(cfg.restart_path)
    [mesh,n,background,cfg]=load_radial_background(radial_checkpoint,cfg);
    t=0; steps=0; rejected=0; cumulative_boundary=zeros(1,4);
    initial_number=reshape(sum(sum(n.*mesh.volume_cm2,1),2),1,4);
    history={}; dt_next=cfg.initial_dt_s;
else
    loaded=load(cfg.restart_path,'state'); state=loaded.state;
    restart_file=cfg.restart_path; cfg=state.cfg;
    names=fieldnames(overrides);
    mutable={'restart_path','end_time_ns','max_steps','max_wall_s','progress_wall_s','checkpoint_wall_s'};
    for k=1:numel(names)
        if ismember(names{k},mutable)
            cfg.(names{k})=overrides.(names{k});
        else
            assert(isequaln(cfg.(names{k}),overrides.(names{k})),['Restart physics changed: ',names{k}]);
        end
    end
    cfg.restart_path=restart_file;
    mesh=state.mesh; n=state.density_cm3; background=state.background;
    t=state.time_s; steps=state.steps; rejected=state.rejected_steps;
    cumulative_boundary=state.cumulative_boundary_per_cm;
    initial_number=state.initial_number_per_cm; history=state.history;
    dt_next=state.dt_next_s;
end
target=cfg.end_time_ns*1e-9;
assert(target>t,'Endpoint must lie beyond checkpoint time.');
ctx=fields2d_initialize(mesh.r_edges_cm,mesh.theta_edges_rad,struct('epsilon_F_per_cm',cfg.epsilon_F_cm));
save(fullfile(out_dir,'configuration.mat'),'cfg','mesh','background');
write_json(fullfile(out_dir,'configuration.json'),struct('settings',cfg,'background',background));
dense_path=fullfile(out_dir,'accepted_scalars.csv');
dense_fid=fopen(dense_path,'w');assert(dense_fid>=0,'Cannot create accepted scalar history.');
dense_cleanup=onCleanup(@close_dense);
fprintf(dense_fid,'time_ns,steps,dt_s,voltage_V,particle_current_A_m,Ie_A_m,Ip_A_m,In_A_m,capacitive_current_A_m,total_ramo_current_A_m,charge_C_m,max_E_V_cm,ne_max_cm3,np_max_cm3,nn_max_cm3,nm_max_cm3,ne_min_cm3,np_min_cm3,nn_min_cm3,nm_min_cm3\n');
timer=tic; lastlog=-Inf; lastsave=-Inf; last_info=struct(); last_fields=struct();
stop_reason='endpoint'; completed=false;
% Replay-only output schedule. These times never enter the time-step selector.
frame_targets_ns=unique([0:2:cfg.end_time_ns cfg.end_time_ns]);
frame_targets_ns=frame_targets_ns(frame_targets_ns<=cfg.end_time_ns);
next_frame=1;
frame_manifest_entries={};
frames_dir=fullfile(out_dir,'frames'); mkdir(frames_dir);
frame_index_path=fullfile(out_dir,'frame_index.csv');
fid=fopen(frame_index_path,'w'); assert(fid>=0,'Cannot create frame index.');
fprintf(fid,'frame,requested_time_ns,actual_time_ns,voltage_V,step,filename\n'); fclose(fid);
if ~isempty(cfg.restart_path)
    % Output-only recovery: import real saved frames; never relabel this
    % checkpoint as a missing earlier requested time or change time stepping.
    prior_root=fileparts(cfg.restart_path);
    prior_manifest_path=fullfile(prior_root,'prior_manifest.json');
    prior_frames_dir=fullfile(prior_root,'prior_frames');
    prior_index_path=fullfile(prior_root,'prior_frame_index.csv');
    assert(isfile(prior_manifest_path) && isfile(prior_index_path), ...
        'Saved prior frame manifest and index are required for a replay restart.');
    prior=jsondecode(fileread(prior_manifest_path));
    past_count=sum(frame_targets_ns<=t*1e9);
    assert(numel(prior)==past_count, ...
        'Earlier requested frame is missing; cannot fabricate it from a later checkpoint.');
    for j=1:numel(prior)
        item=prior(j);
        assert(item.frame==j && isequal(item.requested_times_ns,frame_targets_ns(j)), ...
            'Prior frame order or requested time differs from the replay schedule.');
        assert(strcmp(item.filename,sprintf('frame_%04d.mat',j)), ...
            'Unexpected prior frame filename.');
        assert(item.actual_time_ns>=item.requested_times_ns && item.actual_time_ns<=t*1e9, ...
            'Prior frame time is inconsistent with its target or restart checkpoint.');
        old_frame_path=fullfile(prior_frames_dir,item.filename);
        assert(isfile(old_frame_path),'A manifest-listed prior frame is missing.');
        F=load(old_frame_path,'frame');
        assert(isequal(F.frame.actual_time_ns,item.actual_time_ns) && ...
            isequal(F.frame.requested_times_ns,item.requested_times_ns) && ...
            isequal(F.frame.accepted_step,item.accepted_step) && ...
            isequal(F.frame.voltage_V,item.voltage_V), ...
            'Prior frame contents disagree with their manifest.');
        copyfile(old_frame_path,fullfile(frames_dir,item.filename));
        frame_manifest_entries{end+1}=item;
    end
    next_frame=numel(prior)+1;
    assert(next_frame<=numel(frame_targets_ns) && frame_targets_ns(next_frame)>t*1e9, ...
        'The next requested frame must be later than the restart checkpoint.');
    copyfile(prior_index_path,frame_index_path,'f');
    write_json(fullfile(out_dir,'frames_manifest.json'),frame_manifest_entries);
    fprintf('REPLAY_RESUME time_ns=%.12g prior_frames=%d next_requested_ns=%.12g\n', ...
        t*1e9,numel(prior),frame_targets_ns(next_frame));
end
try
    [k0,info0,fields0]=transition_rhs(t,n,mesh,ctx,cfg);
    last_info=info0; last_fields=fields0;
    save_dense(info0,0);
    save_due_frames();
    record_progress(info0,0,0);
    while t<target
        if steps>=cfg.max_steps, stop_reason='step_limit'; break; end
        if toc(timer)>=cfg.max_wall_s, stop_reason='wall_limit'; break; end
        dt=min([dt_next,info0.dt_bound_s,target-t]);
        local_rejects=0;
        while true
            assert(dt>=cfg.min_dt_s,'Time step underflow.');
            stage=n+dt*k0;
            if any(~isfinite(stage(:))) || any(stage(:)<0)
                reject_step(0.5); continue;
            end
            [k1,info1]=transition_rhs(t+dt,stage,mesh,ctx,cfg);
            if dt>info1.dt_bound_s*(1+1e-12)
                reject_step(max(0.1,0.8*info1.dt_bound_s/dt)); continue;
            end
            trial=0.5*n+0.5*(stage+dt*k1);
            if any(~isfinite(trial(:))) || any(trial(:)<0)
                reject_step(0.5); continue;
            end
            % Embedded Euler/Heun estimate; a normal adaptive step controller,
            % not a tolerance-comparison experiment or a post-step filter.
            denominator=cfg.AbsTol_cm3+cfg.RelTol*max(abs(n),abs(trial));
            error_ratio=max(abs(trial(:)-stage(:))./denominator(:));
            if error_ratio>1
                reject_step(max(0.1,0.8/sqrt(error_ratio))); continue;
            end
            break;
        end
        step_boundary=0.5*dt*(info0.boundary_number_per_cm_s+info1.boundary_number_per_cm_s);
        number0=reshape(sum(sum(n.*mesh.volume_cm2,1),2),1,4);
        number1=reshape(sum(sum(trial.*mesh.volume_cm2,1),2),1,4);
        step_charge=dot([-1 1 -1 0],number1-number0+step_boundary);
        scale=max(sum(number0(1:3)),1);
        assert(abs(step_charge)/scale<cfg.charge_relative_tolerance,'Integrated step charge balance failed.');
        n=trial; t=t+dt; steps=steps+1;
        cumulative_boundary=cumulative_boundary+step_boundary;
        dt_next=dt*min(2,max(0.5,0.9/sqrt(max(error_ratio,1e-12))));
        [k0,info0,fields0]=transition_rhs(t,n,mesh,ctx,cfg);
        last_info=info0; last_fields=fields0;
        save_dense(info0,dt);
        save_due_frames();
        if toc(timer)-lastlog>=cfg.progress_wall_s || t>=target
            record_progress(info0,dt,error_ratio);
        end
        if toc(timer)-lastsave>=cfg.checkpoint_wall_s
            write_checkpoint('live_checkpoint.mat'); lastsave=toc(timer);
        end
    end
    completed=t>=target*(1-1e-12);
    record_progress(last_info,0,0);
    write_checkpoint('checkpoint.mat');
    density_cm3=n; fields=last_fields; time_s=t;
    save(fullfile(out_dir,'fields_final.mat'),'density_cm3','fields','time_s','mesh','cfg','background','-v7.3');
    result=struct('completed',completed,'stop_reason',stop_reason,'time_ns',t*1e9, ...
        'steps',steps,'rejected_steps',rejected,'wall_seconds',toc(timer), ...
        'background_qualified',background.qualified,'background_source',background.source_path, ...
        'ramp_kV_us',cfg.ramp_kV_us,'diagnostics',last_info,'negative_density_clipping',false, ...
        'model_status','2016 physics reconstruction with package Helmholtz photo and conservative FV transport');
    write_json(fullfile(out_dir,'result.json'),result);
    fprintf('TRANSITION_RESULT %s\n',jsonencode(result));
catch err
    write_checkpoint('failure_checkpoint.mat');
    fid=fopen(fullfile(out_dir,'failure.txt'),'w');
    fprintf(fid,'%s',getReport(err,'extended','hyperlinks','off')); fclose(fid);
    close_dense(); clear dense_cleanup;
    rethrow(err);
end
% Flush the accepted-state tail before this case's postprocessing and next case.
close_dense(); clear dense_cleanup;

    function close_dense()
        if dense_fid>=0,fclose(dense_fid);dense_fid=-1;end
    end
    function save_dense(info,accepted_dt)
        values=[t*1e9,steps,accepted_dt,info.voltage_V,info.particle_current_A_m, ...
            info.particle_current_components_A_m,info.capacitive_current_A_m, ...
            info.total_ramo_current_A_m,info.charge_C_m,info.max_E_V_cm, ...
            info.max_density_cm3,info.min_density_cm3];
        fprintf(dense_fid,[repmat('%.17g,',1,numel(values)-1),'%.17g\n'],values);
        if mod(steps,512)==0
            fclose(dense_fid);dense_fid=fopen(dense_path,'a');
            assert(dense_fid>=0,'Cannot reopen scalar history.');
        end
    end
    function reject_step(factor)
        rejected=rejected+1; local_rejects=local_rejects+1;
        assert(local_rejects<=cfg.max_rejects,'Too many rejected attempts for one step.');
        dt=dt*factor;
    end
    function save_due_frames()
        % Save the first ACCEPTED state at/after each requested output time.
        % State, fields and diagnostics all correspond to this actual time.
        while next_frame<=numel(frame_targets_ns) && t>=frame_targets_ns(next_frame)*1e-9
            requested_time_ns=frame_targets_ns(next_frame);
            actual_time_ns=t*1e9; voltage_V=last_info.voltage_V;
            frame=struct('time_s',t,'actual_time_ns',actual_time_ns, ...
                'requested_times_ns',requested_time_ns,'density_cm3',n, ...
                'mesh',mesh,'voltage_V',voltage_V,'fields',last_fields, ...
                'info',last_info,'accepted_step',steps,'cfg',cfg,'background',background, ...
                'replay_label',sprintf('User reactor a=%.9gmm b=%.9gmm; accepted ramp development frames',10*mesh.r_edges_cm(1),10*mesh.r_edges_cm(end)));
            filename=sprintf('frame_%04d.mat',next_frame);
            temp=fullfile(frames_dir,[filename,'.tmp.mat']);
            save(temp,'frame','-v7');
            movefile(temp,fullfile(frames_dir,filename),'f');
            frame_manifest_entries{end+1}=struct('frame',next_frame,'filename',filename, ...
                'requested_times_ns',requested_time_ns,'actual_time_ns',actual_time_ns, ...
                'voltage_V',voltage_V,'accepted_step',steps);
            manifest_temp=fullfile(out_dir,'frames_manifest.json.tmp');
            write_json(manifest_temp,frame_manifest_entries);
            movefile(manifest_temp,fullfile(out_dir,'frames_manifest.json'),'f');
            fid=fopen(frame_index_path,'a'); assert(fid>=0,'Cannot append frame index.');
            fprintf(fid,'%d,%.17g,%.17g,%.17g,%d,%s\n',next_frame, ...
                requested_time_ns,actual_time_ns,voltage_V,steps,filename); fclose(fid);
            fprintf('REPLAY_FRAME requested_ns=%.9g actual_ns=%.12g file=%s\n', ...
                requested_time_ns,actual_time_ns,filename);
            next_frame=next_frame+1;
        end
    end
    function record_progress(info,dt,error_ratio)
        now_number=reshape(sum(sum(n.*mesh.volume_cm2,1),2),1,4);
        charge_balance=dot([-1 1 -1 0],now_number-initial_number+cumulative_boundary);
        relative=abs(charge_balance)/max(sum(initial_number(1:3))+sum(now_number(1:3)),1);
        assert(relative<cfg.charge_relative_tolerance,'Accumulated charge balance failed.');
        entry=info; entry.steps=steps; entry.wall_s=toc(timer); entry.dt_s=dt;
        entry.rejected_steps=rejected; entry.error_ratio=error_ratio;
        entry.accumulated_charge_relative_residual=relative;
        history{end+1}=entry;
        fprintf('TRANSITION t_ns=%.9g step=%d wall_s=%.2f dt_ps=%.4g V=%.7g ne=%.7g np=%.7g E=%.7g Ipart_mA_m=%.7g Icap_mA_m=%.7g reject=%d\n', ...
            t*1e9,steps,toc(timer),dt*1e12,info.voltage_V,max(n(:,:,1),[],'all'), ...
            max(n(:,:,2),[],'all'),info.max_E_V_cm,1e3*info.particle_current_A_m, ...
            1e3*info.capacitive_current_A_m,rejected);
        write_json(fullfile(out_dir,'progress.json'),entry);
        lastlog=toc(timer);
    end
    function write_checkpoint(filename)
        state=struct('time_s',t,'density_cm3',n,'mesh',mesh,'cfg',cfg,'background',background, ...
            'steps',steps,'rejected_steps',rejected,'dt_next_s',dt_next, ...
            'cumulative_boundary_per_cm',cumulative_boundary, ...
            'initial_number_per_cm',initial_number,'history',{history},'last_info',last_info);
        temp=fullfile(out_dir,[filename,'.tmp.mat']);
        save(temp,'state','-v7.3');
        movefile(temp,fullfile(out_dir,filename),'f');
    end
end

function write_json(path,value)
fid=fopen(path,'w'); assert(fid>=0,'Cannot write JSON.');
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
fwrite(fid,jsonencode(value,PrettyPrint=true),'char');
end
