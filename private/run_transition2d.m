function result = run_transition2d(n,mesh,ctx,cfg,background,out)
% Adaptive Euler-Heun integration of the four species on the polar mesh.
assert(~isfile(out) && ~isfolder(out),'Output already exists.');
[ok,msg] = mkdir(out);
assert(ok && isempty(msg),'Cannot create a new output directory.');
frames = fullfile(out,'frames');
mkdir(frames);
save(fullfile(out,'configuration.mat'),'mesh','cfg','background');
fid = fopen(fullfile(out,'accepted_scalars.csv'),'w');
assert(fid>=0,'Cannot open scalar history.');
close_log = onCleanup(@() fclose(fid));
fprintf(fid,['time_ns,steps,dt_s,voltage_V,particle_current_A_m,Ie_A_m,Ip_A_m,In_A_m,' ...
    'capacitive_current_A_m,total_ramo_current_A_m,charge_C_m,max_E_V_cm,' ...
    'ne_max_cm3,np_max_cm3,nn_max_cm3,nm_max_cm3,ne_min_cm3,np_min_cm3,nn_min_cm3,nm_min_cm3\n']);
index = fopen(fullfile(out,'frame_index.csv'),'w');
assert(index>=0,'Cannot open frame index.');
close_index = onCleanup(@() fclose(index));
fprintf(index,'frame,requested_time_ns,actual_time_ns,voltage_V,step,filename\n');

t = 0;
target = cfg.end_time_ns*1e-9;
times = unique([0:2:cfg.end_time_ns cfg.end_time_ns]);
next = 1;
steps = 0;
rejected = 0;
dt_next = cfg.initial_dt_s;
number0 = inventory(n,mesh);
initial = number0;
boundary = zeros(1,4);
timer = tic;
[k0,info,fields] = transition_rhs(t,n,mesh,ctx,cfg);
record(0);
while t < target
    assert(steps<cfg.max_steps && toc(timer)<cfg.max_wall_s,'Integration limit reached.');
    dt = min([dt_next,info.dt_bound_s,target-t]);
    % Avoid a final residual shorter than one floating-point increment.
    if abs((target-t)-dt)<=eps(target), dt=target-t; end
    accepted = false;
    for attempt = 0:cfg.max_rejects
        assert(dt>=cfg.min_dt_s,'Time step underflow.');
        stage = n+dt*k0;
        factor = 0.5;
        if all(isfinite(stage(:))) && min(stage(:))>=0
            [k1,predictor] = transition_rhs(t+dt,stage,mesh,ctx,cfg);
            if dt>predictor.dt_bound_s*(1+1e-12)
                factor = max(0.1,0.8*predictor.dt_bound_s/dt);
            else
                trial = 0.5*n+0.5*(stage+dt*k1);
                if all(isfinite(trial(:))) && min(trial(:))>=0
                    scale = cfg.AbsTol_cm3+cfg.RelTol*max(abs(n),abs(trial));
                    err = max(abs(trial(:)-stage(:))./scale(:));
                    if err<=1
                        accepted = true;
                        break
                    end
                    factor = max(0.1,0.8/sqrt(err));
                end
            end
        end
        dt = dt*factor;
        rejected = rejected+1;
    end
    assert(accepted,'Too many rejected time steps.');
    flux = 0.5*dt*(info.boundary_number_per_cm_s+predictor.boundary_number_per_cm_s);
    number1 = inventory(trial,mesh);
    charge = dot([-1 1 -1 0],number1-number0+flux);
    assert(abs(charge)/max(sum(number0(1:3)),1)<cfg.charge_relative_tolerance, ...
        'Integrated step charge balance failed.');
    boundary = boundary+flux;
    number0 = number1;
    n = trial;
    t = t+dt;
    steps = steps+1;
    dt_next = dt*min(2,max(0.5,0.9/sqrt(max(err,1e-12))));
    [k0,info,fields] = transition_rhs(t,n,mesh,ctx,cfg);
    record(dt);
end
density_cm3 = n;
time_s = t;
save(fullfile(out,'fields_final.mat'),'density_cm3','fields','time_s','mesh','cfg','background','-v7.3');
result = struct('completed',true,'stop_reason','endpoint','time_ns',t*1e9, ...
    'steps',steps,'rejected_steps',rejected,'wall_seconds',toc(timer), ...
    'ramp_kV_us',cfg.ramp_kV_us,'diagnostics',info);

    function record(dt_s)
        values = [t*1e9,steps,dt_s,info.voltage_V,info.particle_current_A_m, ...
            info.particle_current_components_A_m,info.capacitive_current_A_m, ...
            info.total_ramo_current_A_m,info.charge_C_m,info.max_E_V_cm, ...
            info.max_density_cm3,info.min_density_cm3];
        fprintf(fid,[repmat('%.17g,',1,numel(values)-1),'%.17g\n'],values);
        % Save the first accepted state at or beyond each 2 ns target.
        while next<=numel(times) && t>=times(next)*1e-9
            balance = dot([-1 1 -1 0],number0-initial+boundary);
            denom = max(sum(initial(1:3))+sum(number0(1:3)),1);
            assert(abs(balance)/denom<cfg.charge_relative_tolerance,'Cumulative charge imbalance.');
            frame = struct('time_s',t,'actual_time_ns',t*1e9, ...
                'requested_times_ns',times(next),'density_cm3',n,'mesh',mesh, ...
                'voltage_V',info.voltage_V,'fields',fields,'info',info, ...
                'accepted_step',steps,'cfg',cfg,'background',background);
            filename = sprintf('frame_%04d.mat',next);
            save(fullfile(frames,filename),'frame','-v7');
            fprintf(index,'%d,%.17g,%.17g,%.17g,%d,%s\n',next,times(next),t*1e9,info.voltage_V,steps,filename);
            next = next+1;
        end
    end
end

function total = inventory(n,mesh)
total = reshape(sum(sum(n.*mesh.volume_cm2,1),2),1,4);
end
