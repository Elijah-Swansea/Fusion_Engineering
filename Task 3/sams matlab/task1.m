clear all
clc
close all

%-------------------

Mass_D = 2.014102; % All below in [U]
Mass_T = 3.016049;
Mass_Li6 = 6.015123;
Mass_Be9 = 9.012183;
Mass_He4 = 4.002602;
Mass_n = 1.008665;
Mass_Li7 = 7.016003;


%% DELIVERABLE 1

Delta_Ef = 17.59; % All below in [MeV]
E_n = 14.05; % 79.9%
E_alpha = 3.54; % 20.1%

Q_Li6 = 4.78; % exothermic, thermal neutron
Q_Li7 = -2.47; % endothermic, fast neutron
Q_Be9 = -1.67; % endothermic
Ef = 22.27; % total energy recovered per D-T reaction crediting Q6 only

M = Ef/Delta_Ef; % Energy Multiplication from Li6
P_fus = 500; % [MW]
MeVJ = 1.602e-13; % MeV to Joules

N = (P_fus*1e6)/(Delta_Ef*MeVJ); % reactions per second
P_n = 14.05*MeVJ*N*1e-6; % [MW]
P_alpha = 3.54*MeVJ*N*1e-6; % [MW]
P_Li6 = 4.78*MeVJ*N*1e-6; % [MW]

eff = 0.4; % thermal to electric efficiency

P_th = P_n + P_alpha + P_Li6; % thermal power output [MW]
P_E = P_th * eff; % electrical power output [MW]

NA = 6.022e23; % avogradros constant
T_dot = (N*Mass_T)/(NA); % Grams of tritium consumed per second
T_g_per_day = T_dot*3600*24;
T_kg_per_year = T_dot*3600*24*365/1000;

%% DELIVERABLE 2

T = linspace(1,100,1000); % Temperature range from 1 to 100 keV
OV = DT_reactivity(T);

figure(1)
plot(T,OV)
title(' |D-T Reactivity vs Temperature| @ range 1keV to 100keV')
xlabel('Temperature (keV)')
ylabel('Reactivity (m^3/s)')

% all checks below are under 0.4% different to tabulated results on data
% sheet @ D.5, therefore the plot above is accurate
check1 = 100*(OV(5) - 0.13e-22) / (0.5*(OV(5) + 0.13e-22));
check2 = 100*(OV(10) - 1.075e-22) / (0.5*(OV(10) + 1.075e-22));
check3 = 100*(OV(14) - 2.302e-22) / (0.5*(OV(14) + 2.302e-22));
check4 = 100*(OV(20) - 4.269e-22) / (0.5*(OV(20) + 4.269e-22));
check5 = 100*(OV(30) - 6.757e-22) / (0.5*(OV(30) + 6.757e-22));
check6 = 100*(OV(50) - 8.235e-22) / (0.5*(OV(50) + 8.235e-22));

figure(2)
hold on

keVJ = 1.602e-16; % keV to Joules
RATIO = OV./(T*1.602e-16).^2; % <OV>/T^2

plot(T(20:500),RATIO(20:500))
title(' |<OV>/T^2 vs Temperature| @ range 2keV to 50keV')
xlabel('Temperature (keV)')
ylabel('<OV>/T^2')

[RATIO_MAX, I] = max(RATIO); % finding peak ratio
T_star = T(I); % temperature @ peak ratio
plot(T_star, RATIO_MAX, 'ro', 'MarkerSize', 6, 'MarkerFaceColor', 'yellow');
label_str = sprintf('Peak @ %.2f keV', T_star);
text(T_star, RATIO_MAX, ['  ' label_str], 'VerticalAlignment', 'bottom', 'FontSize', 7);

RATIO_ten_per = RATIO_MAX*0.9;
yline(RATIO_ten_per, '--r', '90% peak')

[~, I_plus] = min(abs(RATIO(I:end) - RATIO_ten_per));
I_plus = I_plus + I;
[~, I_minus] = min(abs(RATIO(1:I) - RATIO_ten_per));

T_star_upper = T(I_plus);
T_star_lower = T(I_minus);
xline(T_star_upper, '--g', 'T max')
xline(T_star_lower, '--g', 'T min')

fprintf('The <OV> ratio @ a temperature of %.2f keV is %.2e', T(133), RATIO(133))
fprintf('\n\nThe <OV> ratio @ a temperature of %.2f keV is %.2e', T(500), RATIO(500))


%% DELIVERABLE 3

% this will be done on paper

OV_star = OV(I);
save('my_data.mat', 'P_n','P_E','N','Delta_Ef','OV_star','T_star');