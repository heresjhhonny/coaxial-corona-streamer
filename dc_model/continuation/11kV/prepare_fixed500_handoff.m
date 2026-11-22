function [Bout,path,H]=prepare_fixed500_handoff(B,A,target_V,C,out)
% Algebraic voltage step after the separately declared fixed-time gate.
assert(~isfolder(out),'Fixed500:ExistingHandoff','Refusing to overwrite handoff.');
[Bout,H]=validate_fixed500_handoff(B,A,target_V,C);
mkdir(out);path=fullfile(out,'handoff_checkpoint.mat');save(path,'-struct','Bout','-v7.3');
copy=load(path);assert(isequaln(copy,Bout),'Fixed500:HandoffReload','Handoff changed on save/reload.');
write_reactor_json(fullfile(out,'handoff_validation.json'),H);
write_reactor_json(fullfile(out,'point_origin.json'),Bout.point_origin);
write_reactor_json(fullfile(out,'projection_ledger.json'),Bout.projection_ledger);
end
