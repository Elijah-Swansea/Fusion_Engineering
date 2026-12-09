clear all
close all
clc

load('my_data.mat', 'f','a_opt','b_design'...
    ,'c_opt','Ro_opt','Bo_opt','Vcomp_opt','F_opt','N','Delta_Ef','OV_star','T_star');

a = zeros(1,4);
b = zeros(1,4);
c = zeros(1,4);
Ro = zeros(1,4);
Bo = zeros(1,4);
Vcomp = zeros(1,4);
F = zeros(1,4);

f_design = 0.308; % CHOSEN STRESS ALLOWANCE SHARE FRACTION
for i = 1:4
    [~,idx] = min(abs(f_design - f));
    f_new = f(idx);
    a(i) = a_opt(idx,i);
    c(i) = c_opt(idx,i);
    Ro(i) = Ro_opt(idx,i);
    Bo(i) = Bo_opt(idx,i);
    Vcomp(i) = Vcomp_opt(idx,i);
    F(i) = F_opt(idx,i);
end

%% DELIVERABLE 1

MeVJ = 1.602e-13;
keVJ = 1.602e-16;
muon_o = 1.2566e-6;
atm = 101325;

% ITER
ITER_Ro = 6.2;
ITER_a = 2;
ITER_b = 1.2;
ITER_c = 0.8;
ITER_Bo = 5.3;
ITER_Bmax = 11.8;
ITER_Jmax = 20;
ITER_I = 15;
ITER_P_fus = 500;
ITER_Vp = 840;
ITER_WL = 0.6;
ITER_beta = 2.5;

ITER_Sf = ITER_P_fus / ITER_Vp; % MW/M^3;


% Variants

Vp = zeros(4,1);
Sf = zeros(4,1);
P_fus = 500; % [MW]
n_bar = zeros(4,1);
p = zeros(4,1);
p_atm = zeros(4,1);
beta = zeros(4,1);
k = 1.7;

for i = 1:4
    Vp(i) = 2*pi^2*Ro(i)*a(i)^2; % [m^3]
    %% elongation
    %Vp(i) = Vp(i) * ((1+k^2)/2)^(1/2);
    %%
    Sf(i) = P_fus/Vp(i); % [MW/m^3]
    n_bar(i) = sqrt((4*Sf(i)*1e6)/(OV_star*Delta_Ef*MeVJ)); % [m^-3]
    p(i) = 2*n_bar(i)*T_star*keVJ;
    p_atm(i) = p(i)/atm;
    beta(i) = 2*muon_o*p(i)/(Bo(i)^2);
end

fprintf('pressure A: %.2f [atm]\npressure B: %.2f [atm]\npressure D: %.2f [atm]\n'...
    ,p_atm(1),p_atm(2),p_atm(4))

%% DELIVERABLE 2

beta_N = 2.8;
q_star = [2 2.5 3]';
I = zeros(3,4);
beta_T = zeros(3,4);
n_G = zeros(3,4);
Troyon = zeros(3,4);
Greenwald = zeros(3,4);
names  = {'A','B','C','D'};

for k = 1:3
    for i = 1:4
        I(k,i) = (2*pi*a(i)^2*Bo(i))/(muon_o*Ro(i).*q_star(k)); % [MA]
        beta_T(k,i) = beta_N*I(k,i)*1e-6/(a(i)*Bo(i)); % [%]
        n_G(k,i) = I(k,i)*1e-6/(pi*a(i)^2);
        Troyon(k,i) = beta(i)/beta_T(k,i);
        Greenwald(k,i) = n_bar(i)/n_G(k,i);
    end
end

fprintf("\nAt the safety factor, q = 2.5:\n")
for i = 1:4
    fprintf("\n%s\n",names{i})
    fprintf("Plasma current: %.2f [MA]\n",I(2,i)/1e6)
    fprintf("Troyon Limit: %.2f [perc]\n",beta_T(2,i))
    fprintf("Greenwald Limit: %.2f [10^20 m^-3]\n",n_G(2,i))
    fprintf("Troyon Ratio: %.2f\n",Troyon(2,i)*100)
    fprintf("Greenwald Ratio: %.2f\n",Greenwald(2,i)/1e20)
end

figure(1)
hold on

x = Troyon*100;        
y = Greenwald/1e20;        

xmax = max(2, 1.1*max(x(:)));
ymax = max(2, 1.1*max(y(:)));

colors = lines(4);
green  = [0.2 0.8 0.2];  orange = [1 0.6 0.1];  red = [0.9 0.2 0.2];

% label direction per variant: [dx dy]   (A right, B above, C right, D below)
dir = [1 0; 0 1; 1 0; 0 -1];

% regions (drawn first so the points sit on top)
patch([0 1 1 0],       [0 0 1 1],       green,  'FaceAlpha',0.25,'EdgeColor','none','HandleVisibility','off')  % bottom left
patch([1 xmax xmax 1], [0 0 1 1],       orange, 'FaceAlpha',0.25,'EdgeColor','none','HandleVisibility','off')  % bottom right
patch([0 1 1 0],       [1 1 ymax ymax], orange, 'FaceAlpha',0.25,'EdgeColor','none','HandleVisibility','off')  % top left
patch([1 xmax xmax 1], [1 1 ymax ymax], red,    'FaceAlpha',0.25,'EdgeColor','none','HandleVisibility','off')  % top right

xline(1,'k','LineWidth',1.5,'HandleVisibility','off')
yline(1,'k','LineWidth',1.5,'HandleVisibility','off')

% points: colour = variant, boxed label = q*
for i = 1:4
    scatter(x(:,i), y(:,i), 70, colors(i,:), 'filled', ...
        'MarkerEdgeColor','k', 'DisplayName', names{i})
    for k = 1:3
        if isnan(x(k,i)) || isnan(y(k,i)), continue, end

        if dir(i,1) > 0, ha = 'left';   else, ha = 'center'; end
        if dir(i,2) > 0, va = 'bottom'; elseif dir(i,2) < 0, va = 'top'; else, va = 'middle'; end

        text(x(k,i) + dir(i,1)*0.03*xmax, y(k,i) + dir(i,2)*0.03*ymax, ...
            sprintf('q^*=%.1f', q_star(k)), ...
            'FontSize', 10, 'FontWeight', 'bold', 'Color', 'k', ...
            'BackgroundColor', 'w', 'EdgeColor', 'k', 'Margin', 1.5, ...
            'HorizontalAlignment', ha, 'VerticalAlignment', va)
    end
end

xlim([0 xmax]); ylim([0 ymax])
xlabel('Troyon limit: \beta/\beta_T')
ylabel('Greenwald limit: n̄/n_G')
legend('Location','northwest')
box on

%% DELIVERABLE 2

q      = 2.5;
m      = linspace(0.25, 4, 200)';           % multiplier on the swept quantity
names  = {'A','B','C','D'};
vars   = {'P_{fus}','V_p','B_0','\beta_N'};

% design values per variant (1x4) from your Task 2 results: Vp_d, B0_d, a_d, Ro_d
Tr = nan(numel(m),4,4);  Gr = nan(numel(m),4,4);

for v = 1:4                                % which quantity is swept
    for i = 1:4                            % variant
        args = repmat([P_fus, Vp(i), Bo(i), 2.8], numel(m), 1);
        args(:,v) = args(:,v).*m;          % change this one, hold the rest
        [Tr(:,i,v), Gr(:,i,v)] = limit_ratios(args(:,1), args(:,2), args(:,3), ...
                                              args(:,4), a(i), Ro(i), q, OV_star, T_star);
    end
end
for v = 1:4
    figure
    for i = 1:4
        subplot(2,2,i); hold on
        plot(m, Tr(:,i,v), 'LineWidth', 2, 'DisplayName', 'Troyon \beta/\beta_T')
        plot(m, Gr(:,i,v), 'LineWidth', 2, 'DisplayName', 'Greenwald n/n_G')
        yline(1, 'g--', 'HandleVisibility', 'off')
        title(['Variant ' names{i}])
        xlabel(['multiplier on ' vars{v}]);  ylabel('ratio');  legend
    end
    sgtitle(['Sweep of ' vars{v} ', q^* = ' num2str(q)])
end


%% DELIVERABLE 3
%% VARIANT D OPTIMISE

tr_curve = Tr(:,4,3);
gr_curve = Gr(:,4,3);

% Check if Troyon crosses 1 (min <= 1 and max >= 1)
if min(tr_curve) <= 1 && max(tr_curve) >= 1
    m_Tr = interp1(tr_curve, m, 1);
else
    m_Tr = NaN; % Never crosses 1 in this range
end

% Check if Greenwald crosses 1
if min(gr_curve) <= 1 && max(gr_curve) >= 1
    m_Gr = interp1(gr_curve, m, 1);
else
    m_Gr = NaN;
end

fprintf('\nD: Troyon hits 1 at m = %.4f\n', m_Tr);
fprintf('D: Greenwald hits 1 at m = %.4f\n', m_Gr);

new_Bo_D = m_Gr*Bo(4);
factor_change_D = new_Bo_D/Bo(4);
difference_D = new_Bo_D-Bo(4);

fprintf('\nD has a magnetic field strength multiplier of: %.4f',factor_change_D);
fprintf('\nDs magnetic field strength difference: %.4f [T]\n',difference_D);

%% VARIANT B OPTIMISE

tr_curve = Tr(:,2,3);
gr_curve = Gr(:,2,3);

% Check if Troyon crosses 1 (min <= 1 and max >= 1)
if min(tr_curve) <= 1 && max(tr_curve) >= 1
    m_Tr = interp1(tr_curve, m, 1);
else
    m_Tr = NaN; % Never crosses 1 in this range
end

% Check if Greenwald crosses 1
if min(gr_curve) <= 1 && max(gr_curve) >= 1
    m_Gr = interp1(gr_curve, m, 1);
else
    m_Gr = NaN;
end

fprintf('\nB: Troyon hits 1 at m = %.4f\n', m_Tr);
fprintf('B: Greenwald hits 1 at m = %.4f\n', m_Gr);

new_Bo_B = m_Gr*Bo(2);
factor_change_B = new_Bo_B/Bo(2);
difference_B = new_Bo_B-Bo(2);

fprintf('\nB has a magnetic field strength multiplier of: %.4f',factor_change_B);
fprintf('\nBs magnetic field strength difference: %.4f [T]\n',difference_B);

%% VARIANT A OPTIMISE

tr_curve = Tr(:,1,3);
gr_curve = Gr(:,1,3);

% Check if Troyon crosses 1 (min <= 1 and max >= 1)
if min(tr_curve) <= 1 && max(tr_curve) >= 1
    m_Tr = interp1(tr_curve, m, 1);
else
    m_Tr = NaN; % Never crosses 1 in this range
end

% Check if Greenwald crosses 1
if min(gr_curve) <= 1 && max(gr_curve) >= 1
    m_Gr = interp1(gr_curve, m, 1);
else
    m_Gr = NaN;
end

fprintf('\nA: Troyon hits 1 at m = %.4f\n', m_Tr);
fprintf('A: Greenwald hits 1 at m = %.4f\n', m_Gr);

new_Bo_A = m_Gr*Bo(1);
factor_change_A = new_Bo_A/Bo(1);
difference_A = new_Bo_A-Bo(1);

fprintf('\nA has a magnetic field strength multiplier of: %.4f',factor_change_A);
fprintf('\nAs magnetic field strength difference: %.4f [T]\n',difference_A);

%% COST FUNCTION

B0_new = [new_Bo_A ,new_Bo_B ,0 ,new_Bo_D]; % [T]
Stress_max = [300 300 600 600];
Stress_eff = Stress_max * (1-f_new); % [MPa]
Jmax = [20, 20, 40, 40]; % [MA]
P_E = 254; % [MW]
Bmax = [13, 13, 23, 23]; % [T]
alpha = (Bmax.^2)./(4*muon_o*Stress_eff*1e6);
bore = [0 0 0];
for i = [1 2 4]
    bore(i) = Ro(i) - a(i) - b_design(i) - c(i);
end


for i = [1 2 4]                                   % variants whose B0 are changed
    Bmax_new  = B0_new(i)/(1 - (a(i)+b_design(i))/Ro(i));
    alpha_n   = Bmax_new^2/(4*muon_o*Stress_eff(i)*1e6);
    Cj_n      = Bmax_new/(muon_o*Jmax(i)*1e6);
    Cm_n      = 2*alpha_n*(a(i)+b_design(i))/(1-alpha_n);
    c_n       = Cj_n + Cm_n;
    Vcomp_n   = 2*pi^2*Ro(i)*(a(i)+b_design(i)+c_n)^2;
    F_n       = Vcomp_n/(P_E*1e6);
    bore_n    = Ro(i) - a(i) - b_design(i) - c_n;

    fprintf('\n\n%c_Bo COST OBJECTIVE: Bmax %.1f -> %.1f [T], alpha %.2f -> %.2f, bore %.2f -> %.2fm, F x%.2f = %.2e\n', ...
        'A'+i-1, Bmax(i), Bmax_new ,alpha(i) ,alpha_n ,bore(i) ,bore_n, F_n/F(i), F_n)

    % material cost objective calculation
    Plasma_Bore = 2*pi()^2*Ro(i)*a(i)^2;
    Blanket = 2*pi()^2*Ro(i)*((a(i)+b_design(i))^2-a(i)^2);
    Coil = 2*pi()^2*Ro(i)*((a(i)+b_design(i)+c_n)^2-(a(i)+b_design(i))^2);

    fprintf('\n%c_MATERIAL COST OBJECTIVE: Plasma bore size = %.1f [m^3] / Blanket size = %.1f [m^3] / Coil size = %.1f [m^3]',...
        'A'+i-1, Plasma_Bore, Blanket, Coil)
    CF = Plasma_Bore*5+Blanket+Coil*10;
    fprintf('\n%c_CF: %.3e','A'+i-1, CF)
    
    % blanket lifetime cost objective calculation

    % recirculating power cost objective calculation
    % assumptions
    f_bs = 0.63; gam = 0.3; eta_w = 0.4; invCOP = 350; qcold = 25;

    I = 5*a(i)^2*B0_new(i)/(Ro(i)*q);
    P_CD = I*(1-f_bs)*((n_bar(i))/1e20)*Ro(i)/gam;
    P_CD_elec = P_CD/eta_w;
    P_cryo = invCOP*qcold*Coil/1e6;
    PE_net = P_E - P_CD_elec - P_cryo;

    fprintf('\n\n%c_PCD COST OBJECTIVE: P_CD_electroc = %.1f [MW] / P_cryo = %.1f [MW] / THEREFORE PE_NET = %.1f [MW]',...
        'A'+i-1, P_CD_elec, P_cryo, PE_net)
    CF = Vcomp_n/(PE_net*1e6);
    fprintf('\n%c_CF: %.3e','A'+i-1, CF)

end

%% NEW VARIANT A OPTIMISE

tr_curve = Tr(:,1,2);
gr_curve = Gr(:,1,2);

% Check if Troyon crosses 1 (min <= 1 and max >= 1)
if min(tr_curve) <= 1 && max(tr_curve) >= 1
    m_Tr = interp1(tr_curve, m, 1);
else
    m_Tr = NaN; % Never crosses 1 in this range
end

% Check if Greenwald crosses 1
if min(gr_curve) <= 1 && max(gr_curve) >= 1
    m_Gr = interp1(gr_curve, m, 1);
else
    m_Gr = NaN;
end

fprintf('\nA: Troyon hits 1 at m = %.4f\n', m_Tr);
fprintf('A: Greenwald hits 1 at m = %.4f\n', m_Gr);

m_Tr = 42; % estimate

new_Vp_A = m_Tr*Vp(1);
factor_change_A = new_Vp_A/Vp(1);
difference_A = new_Vp_A-Vp(1);

fprintf('\nA has a plasma volume multiplier of: %.4f',factor_change_A);
fprintf('\nAs plasma volume difference: %.4f [m^3]\n',difference_A);

AR = a(1)/Ro(1);
a_new = (new_Vp_A*AR/(2*pi()^2))^(1/3);
Ro_new = a_new/AR;

    Bmax_new  = Bo(1)/(1 - (a_new+b_design(1))/Ro_new);
    alpha_n   = Bmax_new^2/(4*muon_o*Stress_eff(1)*1e6);
    Cj_n      = Bmax_new/(muon_o*Jmax(1)*1e6);
    Cm_n      = 2*alpha_n*(a_new+b_design(1))/(1-alpha_n);
    c_n       = Cj_n + Cm_n;
    Vcomp_n   = 2*pi^2*Ro_new*(a_new+b_design(1)+c_n)^2;
    F_n       = Vcomp_n/(P_E*1e6);
    bore_n    = Ro_new - a_new - b_design(1) - c_n;

Fx_Vp = F_n/F(1);

fprintf('\n\nA_Vp: Bmax %.1f -> %.1f [T], alpha %.2f -> %.2f, bore %.2f -> %.2fm, F x%.2f = %.2e\n', ...
        Bmax(1), Bmax_new ,alpha(1) ,alpha_n ,bore(1) ,bore_n, F_n/F(1), F_n)

a_new/a(1);

%% material cost objective calculation
Plasma_Bore = 2*pi()^2*Ro_new*a_new^2;
Blanket = 2*pi()^2*Ro_new*((a_new+b_design(1))^2-a_new^2);
Coil = 2*pi()^2*Ro_new*((a_new+b_design(1)+c_n)^2-(a_new+b_design(1))^2);

fprintf('\nA MATERIAL COST OBJECTIVE: Plasma bore size = %.1f [m^3] / Blanket size = %.1f [m^3] / Coil size = %.1f [m^3]',...
     Plasma_Bore, Blanket, Coil)

CF = Plasma_Bore*5+Blanket+Coil*10;
fprintf('\nCF: %.3e',CF)

%% Power recirculation calculaiton#
% assumptions
f_bs = 0.63; gam = 0.3; eta_w = 0.4; invCOP = 350; qcold = 50;

    I = 5*a_new^2*Bo(1)/(Ro_new*q);
    P_CD = I*(1-f_bs)*((n_bar(1))/(sqrt(factor_change_A)*1e20))*Ro_new/gam;
    P_CD_elec = P_CD/eta_w;
    P_cryo = invCOP*qcold*Coil/1e6;
    PE_net = P_E - P_CD_elec - P_cryo;

    fprintf('\n\nA_Vp_PCD COST OBJECTIVE: P_CD_electroc = %.1f [MW] / P_cryo = %.1f [MW] / THEREFORE PE_NET = %.1f [MW]',...
        P_CD_elec, P_cryo, PE_net)
    CF = Vcomp_n/(PE_net*1e6);
    fprintf('\nA_Vp_CF: %.3e\n', CF)

%% Blanket lifetime cost objective calculation

Sw_Vp = Ro_new*4*pi^2*a_new;
L = 0.8*P_fus/Sw_Vp;

Lmax = [2, 0.6, 4, 2.5];
L/Lmax(1);

Blanket_t = 1/L;
for i = [1 2 4]
    Blanket_ts(i) = 1/Lmax(i);
    
    fprintf('\n%c Bo swept BLANKET LIFE COST OBJECTIVE: Time factor = %.2fx',...
        'A'+i-1,Blanket_ts(i))
end
    fprintf('\nA Vp swept BLANKET LIFE COST OBJECTIVE: Time factor = %.2fx',Blanket_t)