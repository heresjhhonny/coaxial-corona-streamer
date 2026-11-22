function c=rebuild_reaction_coefficients(E_V_cm,A8_mode)
% Physical low-field extension of the printed 2016 attachment fit.
% The linear TWO-BODY fit becomes negative below 47.512 Td. Unrestricted
% extrapolation even makes total attachment negative (~-1.15/cm at 5kV/cm),
% which cannot be a particle-producing attachment process. Set only that
% negative reaction channel to zero; keep three-body attachment unchanged.
% This is an explicit reconstruction assumption, not author-confirmed code.
c=air_coefficients(E_V_cm,A8_mode);
N=2.45e19;en=E_V_cm/N;
a2=6.089e-4*en-2.893e-19;
high=en>1.05e-15;a2(high)=8.889e-5*en(high)+2.567e-19;
a3=4.7778e-59*en.^(-1.2749);
c.eta_cm1=N*max(a2,0)+N^2*a3;
c.attachment_extension='Two-body fitted attachment limited to nonnegative; three-body fit unchanged';
end
