function G=fixed500_state_gate(B,R,A,C,required_time_us)
% A is the original unchanged classifier report, NOT a fabricated qualification.
% A must cover every saved state of the just-returned segment. The controller
% applies this gate to every segment, and carries their conjunction forward.
n=B.m.nr;
assert(~isfield(B,'validation_only') || ~B.validation_only,'Fixed500:SyntheticState','Production source cannot be validation-only.');
assert(B.checkpoint_verified && R.completed && strcmp(R.stop_reason,'endpoint'),'Fixed500:Incomplete','A verified complete returned endpoint is required.');
assert(B.last_t==R.time_us && B.run.V0==R.voltage_V && B.run.ramp_kV_us==0);
assert(B.last_t==required_time_us && R.target_us==required_time_us,'Fixed500:Endpoint','Actual endpoint differs from its declared segment target.');
assert(R.all_returned_steps_recorded && R.accepted_csv_rows==R.accepted_steps,'Fixed500:AcceptedPrefix','Returned accepted-prefix evidence is incomplete.');
assert(isempty(R.failure),'Fixed500:SolverFailure','Returned endpoint carries a numerical failure.');
assert(numel(B.last_y)==8*n+1 && all(isfinite(B.last_y)) && all(B.last_y(1:4*n)>=0),'Fixed500:State','Invalid or negative endpoint.');
assert(isequaln(B.settings,C.settings) && B.point_origin.negative_density_projection && ~B.point_origin.new_seed_added);
assert(A.voltage_V==B.run.V0 && A.end_us==B.last_t && A.strict_nonnegative && A.all_tail_saved_samples_admissible);
assert(A.numerical_evidence_window_us(1)<=R.start_us+1e-9 && A.numerical_evidence_window_us(2)>=R.time_us-1e-9,...
 'Fixed500:Coverage','Single-segment numerical evidence must cover the whole newly returned segment.');
assert(A.integrity.passes && A.integrity.projection_ledger_present,'Fixed500:Integrity','Original cumulative charge/Gauss integrity checks failed.');
assert(isfield(B,'projection_ledger') && isequaln(B.projection_ledger,R.projection_ledger),'Fixed500:Ledger','Full result/checkpoint ledger mismatch.');
L=B.projection_ledger;O=B.point_origin;
assert(L.initial_charge_invariant_normalized==O.initial_charge_invariant_normalized);
assert(L.projection_calls>=O.projection_ledger_at_point_start.projection_calls && L.projection_events>=O.projection_ledger_at_point_start.projection_events);
assert(all(L.cumulative_negative_inventory_removed_per_m(:)>=O.projection_ledger_at_point_start.cumulative_negative_inventory_removed_per_m(:)));
p=A.integrity.projection_charge_at_endpoint_C_m;q=L.cumulative_projection_charge_C_m;
assert(abs(p-q)<=128*eps(max([abs(p),abs(q),realmin])),'Fixed500:LedgerUnits','Projection C/m conversion differs beyond serialization/arithmetic roundoff.');
d=reshape(B.last_y(1:4*n),n,4);absorbing=all(d(:,1)==0) && (all(d(:,3)==0)||all(d(:,4)==0));
G=struct('passed',true,'protocol_endpoint_accepted',true,'voltage_V',B.run.V0,'time_us',B.last_t,...
 'segment_start_us',R.start_us,'segment_target_us',R.target_us,'actual_endpoint_complete',true,...
 'original_qualified',A.qualified,'original_state_kind',A.state_kind,'original_minimum_age_satisfied',A.minimum_age_satisfied,...
 'source_depleted_absorbing',absorbing,'new_seed_added',false,'all_new_saved_states_integrity_passed',true,...
 'strict_nonnegative',true,'qualified_was_not_overridden',true,...
 'gate_semantics','Complete fixed-duration numerical endpoint, not a corona qualification or measured inception threshold.');
end
