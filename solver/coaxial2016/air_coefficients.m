function c = air_coefficients(E_V_cm,A8_mode)
% 2016 Appendix A, using cm, V, s and number densities in cm^-3.
% A8_mode must be explicit: the printed thresholds/polynomial units conflict.
arguments
    E_V_cm (:,1) double {mustBePositive,mustBeFinite}
    A8_mode (1,:) char {mustBeMember(A8_mode,{'literal_print','td_reconstruction'})}
end
N=2.45e19;P=760;en=E_V_cm/N;
ion=zeros(size(en));mask=en>1.5e-15;
ion(mask)=2e-16*exp(-7.248e-15./en(mask));
ion(~mask)=6.619e-17*exp(-5.593e-15./en(~mask));
attach2=zeros(size(en));mask=en>1.05e-15;
attach2(mask)=8.889e-5*en(mask)+2.567e-19;
attach2(~mask)=6.089e-4*en(~mask)-2.893e-19;
attach3=4.7778e-59*en.^(-1.2749);
c.alpha_cm1=N*ion;c.eta_cm1=N*attach2+N^2*attach3;
c.mu_e_cm2_Vs=3.1e5/P;c.mu_p_cm2_Vs=1800/P;c.mu_n_cm2_Vs=1800/P;
c.speed_e_cm_s=c.mu_e_cm2_Vs*E_V_cm;
switch A8_mode
    case 'literal_print'
        coordinate=en;bounds=[0.02,0.2,0.45,2,6]*1e-19;
    case 'td_reconstruction'
        % Hypothesis: thresholds are in V*m^2, polynomials take E/N in Td.
        % This makes the upper branches nearly continuous. Not author-confirmed.
        coordinate=en/1e-17;bounds=[2,20,45,200,600];
end
a=zeros(size(en));
i=coordinate>bounds(5);a(i)=5.16524e-18;
i=coordinate>bounds(4)&coordinate<=bounds(5);s=coordinate(i);
a(i)=1.09025e-17-9.56211e-21*s;
i=coordinate>bounds(3)&coordinate<=bounds(4);s=coordinate(i);
a(i)=-4.83689e-18+1.59660e-19*s-4.5072e-22*s.^2;
i=coordinate>bounds(2)&coordinate<=bounds(3);s=coordinate(i);
a(i)=2.303e-18-6.5209e-20*s+1.009e-21*s.^2;
i=coordinate>bounds(1)&coordinate<=bounds(2);s=coordinate(i);
a(i)=-4.69072e-19+3.16824e-19*s-1.13913e-20*s.^2;
c.alpha_m_cm1=N*a;c.A8_mode=A8_mode;
c.beta_ei=2e-7;c.beta_ii=2e-7;c.kd=2e-10;c.kq=2.22e-18;c.O2_cm3=0.2095*N;
end
