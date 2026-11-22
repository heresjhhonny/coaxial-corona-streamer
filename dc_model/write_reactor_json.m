function write_reactor_json(path,value)
% Atomic metadata replacement, with bounded Windows sharing-conflict retry.
tmp=[path,'.tmp'];fid=fopen(tmp,'w');assert(fid>=0,'Cannot open metadata temp file.');
fwrite(fid,jsonencode(value,PrettyPrint=true),'char');fclose(fid);
t=tic;
while true
    [ok,msg]=movefile(tmp,path,'f');
    if ok,break;end
    if toc(t)>10,error('Reactor:OutputIO','Cannot replace %s: %s',path,msg);end
    pause(.1);
end
end
