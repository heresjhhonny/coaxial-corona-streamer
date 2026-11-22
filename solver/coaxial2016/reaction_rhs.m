function [rhs,terms] = reaction_rhs(density,c,photo_cm3_s,spot_cm3_s)
% Density columns: e, positive ion, O2-, O2(a1Delta_g).
% Photoionization/spot sources create electron-positive-ion pairs.
ne=density(:,1);np=density(:,2);nn=density(:,3);nm=density(:,4);
terms.ion=c.alpha_cm1.*c.speed_e_cm_s.*ne;
terms.attachment=c.eta_cm1.*c.speed_e_cm_s.*ne;
terms.ei=c.beta_ei*ne.*np;terms.ii=c.beta_ii*np.*nn;
terms.detachment=c.kd*nm.*nn;
terms.metastable=c.alpha_m_cm1.*c.speed_e_cm_s.*ne;
terms.quench=c.kq*c.O2_cm3*nm;
paired=photo_cm3_s+spot_cm3_s;
rhs=[paired+terms.ion-terms.attachment-terms.ei+terms.detachment, ...
     paired+terms.ion-terms.ei-terms.ii, ...
     terms.attachment-terms.detachment-terms.ii, ...
     terms.metastable-terms.detachment-terms.quench];
end
