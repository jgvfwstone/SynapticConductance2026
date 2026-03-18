% REGRESSION MATLAB: Robust Exponent Fitting for Harris (2015) - FINAL VERSION
% synapseEffVarHarrisv3.m
warning off;
clear; % clc;
clear all;

% Harris Data Points (Conductance Ratio vs Efficiency %) 
G = [0.01, 0.2, 0.5, 0.8, 1.0, 1.5, 3.0, 6.0, 9.0, 12.0];
y_data = [0.01, 38,  62,  65,  100, 83,  73,  56,  46,  35];

% RUN TWICE
%THSI
%a=2.4506; % optimal fit
%OR THIS

% RUN TWICE, once with useoptimala on and once off.
useoptimala=1
inc=1e-6;
if useoptimala % use theoretical value of alpha=2.5.
    a=2.5;    alphas = [a-inc a a+inc];
else
    inc=2; %set rnge of alphas
    a=2.4506; alphas = [a-inc a a+inc];
    alphas = 1:0.0001:3;
end

rmse = zeros(size(alphas));

% find best alpha
for i = 1:length(alphas)
    a = alphas(i);
    
    % The peak of I/E occurs where the derivative is zero.
    % This condition is: alpha = ((1+c)*log(1+c))/c, where c is SNR.
    % We solve for c to ensure the peak is at E=1 (Natural State). 
    % This has not been fit to the data, but it has been set so that max
    % occurs at conductance=1.
    target_f = @(c)     (a*c) / (1+c)     -   log(1+c);
    
    try
        % find value of c that makes deriv deff/dG=0
        % Searching a very wide range for c to avoid the 'sign change' error
        opt_c = fzero(target_f, [1e-10, 1e25]); 

        % CLUDGE
        %opt_c = fzero(target_f, [1, 100]); 

        %opt_c=opt_c*2;
        %opt_c=1;

        % Model: Normalized Efficiency = (log2(1 + c*E^a) / E) normalized to 100%
         model_func = @(G) log2(1 + opt_c * G.^a) ./ G;

        peak_val = model_func(1); % find conductance at G=1
        y_pred = (model_func(G) / peak_val) * 100;
        
        % Calculate Root Mean Square Error (RMSE) 
        rmse(i) = sqrt(mean((y_data - y_pred).^2));
        
    catch
        rmse(i) = NaN; % Skip if root-finding fails
    end
end % End of for loop

% Clean up NaN values and find the best fit
valid_idx = ~isnan(rmse);
valid_alphas = alphas(valid_idx);
valid_rmse = rmse(valid_idx);

[min_err, best_idx] = min(valid_rmse);
best_alpha = valid_alphas(best_idx);

% --- Final Plotting ---
figure(1); clf;
E_fine = linspace(0.01, 13, 1000);

% Generate best fit curve
% find the specific value of c that forces the metabolic efficiency peak to occur exactly at G=1.
%target_f_best = @(c) (best_alpha*c)/(1+c) - log(1+c);
%c_final = fzero(target_f_best, [1e-10, 1e25]); % not needed if use opt_c above
c_final=opt_c;

% define best model which will take E values and retunr eff values.
% best_model = @(G) (log2(1 + c_final * G.^best_alpha) ./ G);
best_model = @(G) (log2(1 + c_final * G.^best_alpha) ./ G );

y_best_curve = (best_model(E_fine) / best_model(1)) * 100;
%y_best_curve = y_best_curve/max(y_best_curve)*100;

hold on
% Fitted curve
if useoptimala
    plot(E_fine, y_best_curve, 'k--', 'LineWidth', 3); hold on;
else
    plot(E_fine, y_best_curve, 'k-', 'LineWidth', 3); hold on;
end

hold on

plot(G, y_data, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 8);

% % Theory
% a=2.5;
% theory_model = @(E) (log2(1 + c_final * E.^a) ./ E);
% y_theory_curve   = (theory_model(E_fine) / best_model(1)) * 100;
% plot(E_fine, y_theory_curve, 'k--', 'LineWidth', 2); hold on;

grid on;
xlabel('Conductance ratio (induced/natural)','FontSize',18);
xlabel('Conductance','FontSize',18);
ylabel('Efficiency (%)');

fprintf('alpha = %.4f\nRMSE = %.4f\n', best_alpha, min_err);

jset_xlim(0,13);
jset_ylim(0,105);

 jdraw_vertical_line(1,'k--')

 box off;
 grid off;

 amax=3;
 set(gca, 'XTick', 0:1:12);

% Optional: Force the labels to be exactly those integers
set(gca, 'XTickLabel', 0:1:12);

jsetfig
hold on
ax = gca; % Get current axes
ax.FontSize = 28;
ax.LineWidth = 3;
box on;
 figure(2);plot(E_fine, y_best_curve);

%%%%%%%%%%%%%%%%%%%%%

Eff_data=y_data;
G_data=G;

% --- Statistics --- FOR fitted model
SS_res = sum((Eff_data - y_pred).^2);
SS_tot = sum((Eff_data - mean(Eff_data)).^2);
R_squared = 1 - (SS_res / SS_tot);

% F-test for significance
n = length(G_data);
if useoptimala % fix alpha=2.5
    p_params = 1; % We only fit the peak alignment 'c'
else
        p_params = 2; % We find alpha and c
end
F_stat = ((SS_tot - SS_res) / p_params) / (SS_res / (n - p_params - 1));
df = n - p_params - 1;
p_val = 1 - jfcdf(F_stat, p_params, df);

fprintf('c_final: %.4f\n', c_final);
fprintf('F: %.4f\ndf=%d\n', F_stat,df);
fprintf('R-squared: %.4f\n', R_squared);
fprintf('p-value:   %.4e\n', p_val);

fprintf('\n\n');

% ==


%return

%%%%%%%%%%%%%%%%%%%%%% THEORY
% --- Statistics --- FOR theory model
    target_f = @(c) (a*c)/(1+c) - log(1+c);
 % Searching a very wide range for c to avoid the 'sign change' error
        opt_c = fzero(target_f, [1e-10, 1e25]); 
% Model: Normalized Efficiency = (log2(1 + c*E^a) / E) normalized to 100%
        model_func = @(E) log2(1 + opt_c * E.^a) ./ E;
        peak_val = model_func(1);
        y_theory = (model_func(G) / peak_val) * 100;

SS_res = sum((Eff_data - y_theory).^2);
SS_tot = sum((Eff_data - mean(Eff_data)).^2);
R_squared = 1 - (SS_res / SS_tot);

% F-test for significance
n = length(G_data);
p_params = 1; % We only fit the peak alignment 'c'
F_stat = ((SS_tot - SS_res) / p_params) / (SS_res / (n - p_params - 1));
df = n - p_params - 1;
p_val = 1 - jfcdf(F_stat, p_params, df);

fprintf('\ny_theory F: %.4f\n', F_stat);

fprintf('y_theory R-squared: %.4f\n', R_squared);
fprintf('y_theory p-value:   %.4e\n', p_val);

figure(2);
xx=-10:110; yy=xx;
 plot(y_theory,y_data,'*',xx,yy);
 jsetfig;
 grid on
 xlabel('Eff theory')
ylabel('Eff data')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%