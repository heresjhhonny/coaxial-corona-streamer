function [Bout,handoff_path,report] = prepare_projected_voltage_handoff(source_checkpoint,source_assessment,target_V,C,out)
% Save a new-voltage algebraic handoff after independent source validation.
assert(isfile(source_checkpoint) && isfile(source_assessment),'IVHandoff:MissingSource','Missing checkpoint/assessment.');
assert(~isfolder(out),'IVHandoff:ExistingOutput','Refusing to overwrite an existing handoff directory.');
B=load(source_checkpoint);A=jsondecode(fileread(source_assessment));
[Bout,report]=validate_projected_voltage_handoff(B,A,target_V,C);
if Bout.validation_only
 validation_file=java.io.File(fullfile(fileparts(fileparts(mfilename('fullpath'))),'validation'));
 output_file=java.io.File(out);
 validation_root=char(validation_file.getCanonicalPath());
 output_path=char(output_file.getCanonicalPath());
 assert(startsWith(lower(output_path),[lower(validation_root),filesep]),...
  'IVHandoff:SyntheticOutsideValidation','Synthetic qualification may only create a handoff inside this experiment validation directory.');
end
Bout.point_origin.source_checkpoint=source_checkpoint;Bout.point_origin.source_assessment=source_assessment;
report.source_checkpoint=source_checkpoint;report.source_assessment=source_assessment;
Bout.handoff_report=report;
mkdir(out);handoff_path=fullfile(out,'handoff_checkpoint.mat');
save(handoff_path,'-struct','Bout','-v7.3');
verify=load(handoff_path);assert(isequaln(verify,Bout),'IVHandoff:ReloadMismatch','Saved handoff differs after reload.');
write_reactor_json(fullfile(out,'handoff_validation.json'),report);
write_reactor_json(fullfile(out,'point_origin.json'),Bout.point_origin);
write_reactor_json(fullfile(out,'projection_ledger.json'),Bout.projection_ledger);
end
