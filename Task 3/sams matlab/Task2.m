clear all
clc
close all

MeVJ = 1.602e-13; % [J]
keVJ = 1.602e-16; % [J]
atm = 4.49e5; % [Pa]
b = 1e-28; % [m^2]

%% DELIVERABLE 1

N_Be9 = 1.2e29; % Neutron multiplication [m^-3]
N_Li7 = 4.5e28; % slowing down [m^-3]
N_Li6 = 5e28; % Breeding [m^-3]
N_Natural_Li6 = 0.075*N_Li7; % [m^-3]

CS_Be9 = 0.6*b; % cross sections
CS_Li7 = 1*b; % cross sections
CS_Li6 = 950*b; % cross sections

MFP_mult = 1/(N_Be9*CS_Be9); % [m]
MFP_sd = 1/(N_Li7*CS_Li7); % [m]
MFP_br = 1/(N_Li6*CS_Li6); % [m]

MFP_natural_br = 1/(N_Natural_Li6*CS_Li6); % [m]

diff = MFP_sd/MFP_natural_br;

fprintf('The mean free path for slowing down using Li7 is %.2f times \nlarger than the natural breeding at 14.05 MeV using Li6\n',diff)

As = linspace(10,1000,1000); % attenuation factor
x_sh = MFP_sd*log(As); % shielding thickness [m]
b = MFP_mult + x_sh + MFP_br;

fprintf('\nwhen As = 10,  b = %.4f [m]\nwhen As = 100,  b = %.4f [m]\nwhen As = 1000,  b = %.4f [m]\n'...
    ,b(1),b(92),b(1000))

figure(1)
plot(As,b)
title('Attenuation Factor (As) vs Blanket thickness (b)')
xlabel('As')
ylabel('b [m]')
yline(b(92), '--g', 'As = 100')
yline(b(193), '--g', 'As = 200')
yline(b(495), '--g', 'As = 500')
yline(b(758), '--g', 'As = 750')

%% DELIVERABLE 2

As_design = 100; % Attenuation factor chosen for rest of design
[~, I] = min(abs(As_design - As));
b_design = [1, 1, 1, 0.5];
b_design(1:3) = b(I); % breeding blanket length for chosen As_design


Bmax = [13, 13, 23, 23]; % [T]

Stress_max = [300, 300, 600, 600]; % [MPa]

Jmax = [20, 20, 40, 40]; % [MA/m^2]

Lmax = [2, 0.6, 4, 2.5]; % [MW/m^2]

muon_o = 1.2566e-6;

Cj = Bmax./(muon_o*Jmax*1e6);
alpha = (Bmax.^2)./(4*muon_o*Stress_max*1e6);

a = linspace(0.01,5,2500);
Cm = zeros(length(a),4);
for i = 1:4    
    Cm(:,i) = (2*alpha(i).*(a+b_design(i)))./(1-alpha(i));
end

figure(2)
hold on
plot(Cm(:,1),a, '-',  'LineWidth', 2)
plot(Cm(:,2),a, '--',  'LineWidth', 2)
plot(Cm(:,3),a)
plot(Cm(:,4),a)
legend('A','B','C','D')
xlabel('inboard minor length, a [m]')
ylabel('C [m]')

% Cm has a direct linear relationship with a therefore can be either larger
% or smaller than Cj depending on a

a_design = 0.51; % chosen a (for now)
B_MAX_RANGE = linspace(8,60,61-8);
Cj_RANGE = zeros(length(B_MAX_RANGE),4);
Alpha_RANGE = zeros(length(B_MAX_RANGE),4);
Cm_RANGE = zeros(length(B_MAX_RANGE),4);

%------------------------
% this section doesnt really do much except rind the array point where a is
% a_design
[~,I] = min(abs(a_design - a));
a_design = a(I);
%------------------------

for i = 1:4
    Cj_RANGE(:,i) = B_MAX_RANGE./(muon_o*Jmax(i)*1e6);
    Alpha_RANGE(:,i) = (B_MAX_RANGE.^2)./(4*muon_o*Stress_max(i)*1e6);
    Cm_RANGE(:,i) = (2*Alpha_RANGE(:,i).*(a_design+b_design(1,i)))./(1-Alpha_RANGE(:,i));
end

%------------------------
% Cj plots
figure(3)
hold on
plot(B_MAX_RANGE(1:23),Cj_RANGE(1:23,1), '-',  'LineWidth', 2)
plot(B_MAX_RANGE(1:23),Cj_RANGE(1:23,2), '--',  'LineWidth', 2)
plot(B_MAX_RANGE(1:23),Cj_RANGE(1:23,3), '-',  'LineWidth', 2)
plot(B_MAX_RANGE(1:23),Cj_RANGE(1:23,4), '--',  'LineWidth', 2)
title('|Cj vs Bmax| @ a design = ',a_design)
legend('A','B','C','D')
xlabel('Bmax [T]')
ylabel('Cj [m]')

%------------------------
% ALPHA plots

% ALPHA unity find for A, B, C and D
H = [4;1];
for i = 1:4
    [~,H(i)] = min(abs(1 - Alpha_RANGE(:,i)));
end

fprintf(['\nAlpha reaches unity for A and B at %.0f Tesla\n' ...
    'Alpha reaches unity for C and D at %.0f Tesla\n']...
    ,B_MAX_RANGE(H(1)),B_MAX_RANGE(H(3)))

figure(4)
hold on
plot(B_MAX_RANGE(1:H(1)),Alpha_RANGE(1:H(1),1), '-',  'LineWidth', 2)
plot(B_MAX_RANGE(1:H(2)),Alpha_RANGE(1:H(2),2), '--',  'LineWidth', 2)
plot(B_MAX_RANGE(1:H(3)),Alpha_RANGE(1:H(3),3), '-',  'LineWidth', 2)
plot(B_MAX_RANGE(1:H(4)),Alpha_RANGE(1:H(4),4), '--',  'LineWidth', 2)
title('|Alpha vs Bmax| @ a design = ',a_design)
legend('A','B','C','D')
xlabel('Bmax [T]')
ylabel('Alpha')

%------------------------
% Cm plots
figure(5)
hold on
plot(B_MAX_RANGE(1:23),Cm_RANGE(1:23,1), '-',  'LineWidth', 2)
plot(B_MAX_RANGE(1:23),Cm_RANGE(1:23,2), '--',  'LineWidth', 2)
plot(B_MAX_RANGE(1:23),Cm_RANGE(1:23,3))
plot(B_MAX_RANGE(1:23),Cm_RANGE(1:23,4))
title('|Cm vs Bmax| @ a design = ',a_design)
legend('A','B','C','D')
xlabel('Bmax [T]')
ylabel('Cm [m]')

%------------------------
% C plots
figure(6)
hold on
C_RANGE = Cj_RANGE+Cm_RANGE;
plot(B_MAX_RANGE(1:23),C_RANGE(1:23,1), '-',  'LineWidth', 2)
plot(B_MAX_RANGE(1:23),C_RANGE(1:23,2), '--',  'LineWidth', 2)
plot(B_MAX_RANGE(1:23),C_RANGE(1:23,3))
plot(B_MAX_RANGE(1:23),C_RANGE(1:23,4))
title('|C vs Bmax| @ a design = ',a_design)
legend('A','B','C','D')
xlabel('Bmax [T]')
ylabel('C [m]')

%% DELIVERABLE 3

load('my_data.mat', 'P_n','P_E','Delta_Ef','N','OV_star','T_star')
N;
Delta_Ef;
OV_star;
T_star;

Sw = P_n./Lmax; % area of 1st wall [m^2]
%% elongation
k = 1.7;
Sw = Sw; %* ((1+k^2)/2)^(1/2);
%%
q = 0.05*length(a);
a = a(q:end)';

Ro = zeros(length(a),4);
Bo = zeros(length(a),4);
Vcomp = zeros(length(a),4);
c = zeros(length(a),4);
F = zeros(length(a),4);

M = zeros(4);
BORE = zeros(length(a),4);
AR = zeros(length(a),4);

%% variable calcuations

for i = 1:4
    c(:,i) = Cj(i) + Cm(q:end,i);
    Ro(:,i) = Sw(i)./(4*(pi^2)*a);
    Bo(:,i) = Bmax(i)*(1-(a+b_design(i))./Ro(:,i));
    Vcomp(:,i) = 2*(pi^2)*Ro(:,i).*(a+b_design(i)+c(:,i)).^2;
    F(:,i) = Vcomp(:,i)/(P_E*1e6);
    [~,M(i)] = min(F(:,i));

    BORE(:,i) = Ro(:,i) - a - b_design(i) - c(:,i);
    AR(:,i) = a./Ro(:,i);
end

fprintf('\nwithout engineering constraints...\nA min F at a = %.2f [m]\nB min F at a = %.2f [m]\nC min F at a = %.2f [m]\nD min F at a = %.2f [m]\n'...
    ,a(M(1)),a(M(2)),a(M(3)),a(M(4)))

BORE_idx = zeros(1,4);
AR_idx_U = zeros(1,4);
AR_idx_L = zeros(1,4);
BORE_limit = zeros(1,4);
AR_upper_limit = zeros(1,4);
AR_lower_limit = zeros(1,4);

%------------------------
% making sure the index for the engineering constraints limits is INSIDE
% the acceptible criteria and not OUTSIDE

for i = 1:4
    [~,BORE_idx(i)] = min(abs(0.3 - BORE(:,i)));
    [~,AR_idx_U(i)] = min(abs(0.5 - AR(:,i)));
    [~,AR_idx_L(i)] = min(abs(0.2 - AR(:,i)));

    BORE_limit(i) = BORE(BORE_idx(i),i);
    if BORE_limit(i) < 0.3
        BORE_idx(i) = BORE_idx(i) - 1;
        BORE_limit(i) = BORE(BORE_idx(i),i);
    end

    AR_upper_limit(i) = AR(AR_idx_U(i),i);
    if AR_upper_limit(i) > 0.5
        AR_idx_U(i) = AR_idx_U(i) - 1;
        AR_upper_limit(i) = AR(AR_idx_U(i),i);
    end

    AR_lower_limit(i) = AR(AR_idx_L(i),i);
    if AR_lower_limit(i) < 0.2
        AR_idx_L(i) = AR_idx_L(i) + 1;
        AR_lower_limit(i) = AR(AR_idx_L(i),i);
    end

end

a(BORE_idx);
a(AR_idx_U);
a(AR_idx_L);
a_valid = cell(1,4);
valid_idx = cell(1,4);

for i = 1:4
    ok = intersect(a(1:BORE_idx(i)), a(AR_idx_L(i):AR_idx_U(i)));
    valid_idx{i} = find(ok);
    a_valid{i} = a(valid_idx{i});
end

%% stress allowance share fraction 

f = linspace(0,1,101);
Stress_eff = zeros(length(f),4);

for i = 1:4
    Stress_eff(:,i) = Stress_max(i).*(1-f);
end

%% new variable calcuations

Cm_opt = zeros(length(f),4);
v = zeros(1,4);
c_opt = zeros(length(f),4);
Ro_opt = zeros(length(f),4);
Bo_opt = zeros(length(f),4);
Vcomp_opt = zeros(length(f),4);
F_opt = zeros(length(f),4);
a_opt = zeros(length(f),4);
[a_lo, a_hi] = deal(nan(length(f),4));

for i = 1:4
    for k = 1:length(f)
    % curves over ALL a for this

    alpha_k = (Bmax(i).^2)./(4*muon_o*Stress_eff(k,i)*1e6);
    if alpha_k >= 1, continue, end

    Cm_k = (2*alpha_k.*(a+b_design(i)))./(1-alpha_k);
    c_k = Cj(i) + Cm_k;
    BORE_k = Ro(:,i) - a - b_design(i) - c_k;
    AR_k   = a./Ro(:,i);
    V_k = 2*(pi^2)*Ro(:,i).*(a + b_design(i) + c_k).^2;
    F_k = V_k/(P_E*1e6);

    % valid subset for THIS f
    poo = find(BORE_k >= 0.3 & AR_k >= 0.2 & AR_k <= 0.5);
    if isempty(poo), continue, end
    a_lo(k,i) = a(poo(1));       % smallest valid a
    a_hi(k,i) = a(poo(end)); 

    % optimum a for THIS f
    [~,j] = min(F_k(poo));
    m = poo(j);
    a_opt(k,i) = a(m);
    if ~isempty(m)
        Bo_opt(k,i) = Bo(m,i);
        Vcomp_opt(k,i) = V_k(m);
        Ro_opt(k,i) = Ro(m,i);
        F_opt(k,i) = F_k(m);
        c_opt(k,i) = c_k(m);
    end    
    end
end

%% variables of variants plots

%-----------------------------------------------
figure(7)
%-----------------------------------------------

% F vs a
subplot(2,2,1)
hold on
plot(a,F(:,1))
plot(a,F(:,2))
plot(a,F(:,3))
plot(a,F(:,4))
title('F vs a')
legend('A','B','C','D')
xlabel('a   [ m ]')
ylabel('F   [ m^3 / W ]')

%------------------------
% BORE vs a
subplot(2,2,2)
hold on
plot(a,BORE(:,1))
plot(a,BORE(:,2))
plot(a,BORE(:,3))
plot(a,BORE(:,4))
title('BORE vs a')
legend('A','B','C','D')
xlabel('a   [ m ]')
ylabel('BORE   [ m ]')

%------------------------
% ASPECT RATIO vs a
subplot(2,2,3)
hold on
plot(a,AR(:,1))
plot(a,AR(:,2))
plot(a,AR(:,3))
plot(a,AR(:,4))
title('ASPECT RATIO vs a')
legend('A','B','C','D')
xlabel('a   [ m ]')
ylabel('ASPECT RATIO')

%-----------------------------------------------
figure(8)
%-----------------------------------------------

% BORE limit
subplot(2,2,1)
hold on
plot(a(1:BORE_idx(1)),BORE(1:BORE_idx(1),1))
plot(a(1:BORE_idx(2)),BORE(1:BORE_idx(2),2))
plot(a(1:BORE_idx(3)),BORE(1:BORE_idx(3),3))
plot(a(1:BORE_idx(4)),BORE(1:BORE_idx(4),4))
title('|BORE vs a| with BORE contraint')
legend('A','B','C','D')
xlabel('a   [ m ]')
ylabel('BORE   [ m ]')

% AR limit
subplot(2,2,2)
hold on
plot(a(AR_idx_L(1):AR_idx_U(1)),AR(AR_idx_L(1):AR_idx_U(1),1))
plot(a(AR_idx_L(2):AR_idx_U(2)),AR(AR_idx_L(2):AR_idx_U(2),2))
plot(a(AR_idx_L(3):AR_idx_U(3)),AR(AR_idx_L(3):AR_idx_U(3),3))
plot(a(AR_idx_L(4):AR_idx_U(4)),AR(AR_idx_L(4):AR_idx_U(4),4))
title('|ASPECT RATIO vs a| with AR constraint')
legend('A','B','C','D')
xlabel('a   [ m ]')
ylabel('ASPECT RATIO')

% F using both constraints
subplot(2,2,3)
hold on
names = {'A','B','C','D'}; % USED FOR ALL GRAPHS BELOW
for i = 1:4
    plot(a_valid{i}, F(valid_idx{i},i), '-o',  'LineWidth', 2,   'MarkerIndices'...
        , [1 numel(a_valid{i})]...
        ,'displayname', names{i}, 'MarkerFaceColor', 'auto', 'MarkerSize', 7)
end
title('|F vs a| using both constraints')
legend('location','best')
xlabel('a   [ m ]')
ylabel('F   [ m^3 / W ]')


%-----------------------------------------------
figure(9)
%-----------------------------------------------

% c vs a
subplot(2,2,1)
hold on
for i = 1:4
    plot(a_valid{i}, c(valid_idx{i},i), '-o',  'LineWidth', 2,   'MarkerIndices'...
        , [1 numel(a_valid{i})]...
        ,'displayname', names{i}, 'MarkerFaceColor', 'auto', 'MarkerSize', 7)
end
title('c vs a')
legend('location','best')
xlabel('a   [ m ]')
ylabel('c   [ m ]')

%------------------------
% Ro vs a
subplot(2,2,2)
hold on
for i = 1:4
    plot(a_valid{i}, Ro(valid_idx{i},i), '-o',  'LineWidth', 2,   'MarkerIndices'...
        , [1 numel(a_valid{i})]...
        ,'displayname', names{i}, 'MarkerFaceColor', 'auto', 'MarkerSize', 7)
end
title('Ro vs a')
legend('location','best')
xlabel('a   [ m ]')
ylabel('Ro   [ m ]')

%------------------------
% Bo vs a
subplot(2,2,3)
hold on
for i = 1:4
    plot(a_valid{i}, Bo(valid_idx{i},i), '-o',  'LineWidth', 2,   'MarkerIndices'...
        , [1 numel(a_valid{i})]...
        ,'displayname', names{i}, 'MarkerFaceColor', 'auto', 'MarkerSize', 7)
end
title('Bo vs a')
legend('location','best')
xlabel('a   [ m ]')
ylabel('Bo   [ T ]')

%------------------------
% Vcomp vs a
subplot(2,2,4)
hold on
for i = 1:4
    plot(a_valid{i}, Vcomp(valid_idx{i},i), '-o',  'LineWidth', 2,   'MarkerIndices'...
        , [1 numel(a_valid{i})]...
        ,'displayname', names{i}, 'MarkerFaceColor', 'auto', 'MarkerSize', 7)
end
title('Vcomp vs a')
legend('location','best')
xlabel('a   [ m ]')
ylabel('Vcomp   [ m^3 ]')

%-----------------------------------------------
figure(10)
%-----------------------------------------------

names  = {'A','B','C','D'};
colors = lines(4);
fx = f(:);

for i = 1:4
    subplot(2,2,i); hold on
    ok = ~isnan(a_lo(:,i));
    if any(ok)
        fill([fx(ok); flipud(fx(ok))], [a_lo(ok,i); flipud(a_hi(ok,i))], ...
            colors(i,:), 'FaceAlpha', 0.3, 'EdgeColor', 'none', ...
            'DisplayName', 'valid range')
        plot(fx, a_opt(:,i), 'k', 'LineWidth', 1.5, 'DisplayName', 'optimum a')
    end
    title(['Variant ' names{i}])
    xlabel('f'); ylabel('a [m]'); legend('Location','best')
end

for fk = [0.05 0.1 0.11 0.15 0.2 0.25 0.3 0.35 0.4 0.45 0.5]
    [~,k] = min(abs(f - fk));
    fprintf('\nf = %.2f\n', f(k))
    disp(table(names', a_opt(k,:)', c_opt(k,:)', Ro_opt(k,:)', Bo_opt(k,:)', Vcomp_opt(k,:)', F_opt(k,:)', ...
        'VariableNames', {'Variant','a','c','Ro','Bo', 'Vcomp','F'}))
end

%-----------------------------------------------
figure(11)
%-----------------------------------------------

names  = {'A','B','C','D'};
colors = lines(4);

for p = 1:2
    subplot(1,2,p); hold on
    if p == 1
        Y = Vcomp_opt;  yl = 'Vcomp [m^3]';  ttl = 'Vcomp vs f';
    else
        Y = F_opt;      yl = 'F [m^3/W]';    ttl = 'F vs f';
    end
    for i = 1:4
        plot(f, Y(:,i), 'Color', colors(i,:), 'LineWidth', 2, ...
            'DisplayName', names{i})
        last = find(~isnan(Y(:,i)), 1, 'last');       % mark where the variant fails
        if ~isempty(last) && last < numel(f)
            plot(f(last), Y(last,i), 'x', 'Color', colors(i,:), ...
                'MarkerSize', 10, 'LineWidth', 2, 'HandleVisibility', 'off')
        end
    end
    xlabel('f'); ylabel(yl); title(ttl); legend('Location','northwest'); grid on
end

%% saves for task 3

save('my_data.mat', 'f','a_opt','b_design','c_opt','Ro_opt',...
    'Bo_opt','Vcomp_opt','F_opt','N','Delta_Ef','OV_star','T_star');