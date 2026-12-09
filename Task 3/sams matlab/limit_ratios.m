function [Tr, Gr] = limit_ratios(P_fus, Vp, Bo, betaN, a, Ro, qs, OV_star, T_star)
    MeVJ = 1.602e-13;  keVJ = 1.602e-16;  mu0 = 1.2566e-6;  Delta_Ef = 17.59;

    n_bar = sqrt(4*(P_fus./Vp)*1e6 ./ (OV_star*Delta_Ef*MeVJ));   % m^-3
    p     = 2*n_bar*T_star*keVJ;                                  % Pa
    beta  = 100*2*mu0*p./Bo.^2;                                   % %
    I     = 2*pi*a^2*Bo./(mu0*Ro*qs)*1e-6;                        % MA
    beta_T = betaN.*I./(a*Bo);                                     % %
    n_G    = I/(pi*a^2);                                          % 1e20 m^-3

    Tr = beta./beta_T;
    Gr = (n_bar/1e20)./n_G;
end