% Market vs educated-guess comparison of ATM variance, skew and
% curvature, for Heston and double Heston -- standalone version of
% skew_comp.m's first part (the calibrated-model comparison there is
% dropped), using the canonical Function/InitialGuess.m (NOT the
% InitialGuess10.m variant skew_comp.m calls, which has a known bug in
% the rho search bound for a positive fitted skew -- see conversation).
%
% Requires vol0, S0, Yt_mat0, Yb_mat0, tau_mat0, K0, Yt_mat, Yb_mat,
% opflag_mat, tau_mat, theta_mat, mid_col_index, K already in the
% workspace (i.e. run after LoadMarketData/DataProcess).

% Make sure this project's own Function/ (with InitialGuess.m) is on the
% path and takes priority, regardless of the current folder or of other
% test folders also on the MATLAB path (which may shadow it with a
% same-named InitialGuess.m of their own).
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'Function'));

[nTau, nX] = size(vol0);
atm_col = (nX + 1)/2;
atmVar = vol0(:, atm_col).^2;

F0 = (S0 .* exp((Yt_mat0 - Yb_mat0) .* tau_mat0));
X = log(K0./F0);
dsigma2_dX_atm = zeros(nTau,1);
%Variance skew
for i = 1:nTau
    % Previous and next X values
    X_prev = X(i, atm_col-1);
    X_next = X(i, atm_col+1);
    % Corresponding volatilities
    vol_prev = vol0(i, atm_col-1).^2;
    vol_next = vol0(i, atm_col+1).^2;
    % Central difference derivative
    dsigma2_dX_atm(i) = (vol_next - vol_prev) / (X_next - X_prev);
end


%% Variance curvature
d2sigma2_dX2_atm = zeros(nTau,1);

for i = 1:nTau
    % Previous, current, and next X
    X_prev = X(i, atm_col-1);
    X_next = X(i, atm_col+1);
    X_curr = X(i, atm_col);

    % Corresponding vols
    vol_prev = vol0(i, atm_col-1).^2;
    vol_curr = vol0(i, atm_col).^2;
    vol_next = vol0(i, atm_col+1).^2;

    % Step sizes
    h_prev = X_curr - X_prev;
    h_next = X_next - X_curr;

    % Central difference (non-uniform step)
    d2sigma2_dX2_atm(i) = 2 * ( (vol_prev - vol_curr)/(h_prev*(h_prev+h_next)) ...
                              + (vol_next - vol_curr)/(h_next*(h_prev+h_next)) );
end

tau = tau_mat0(:, atm_col);
tau = tau(:);
atmVar_market = atmVar(:);
skewVar_market = dsigma2_dX_atm(:);
curvVar_market = d2sigma2_dX2_atm(:);

% Educated guesses (canonical InitialGuess.m, N=1 Heston / N=2 double Heston)
[p0SH, atmVar_guessSH, atmSkew_guessSH] = InitialGuess(vol0,S0, Yt_mat0, Yb_mat0, tau_mat0, K0, Yt_mat, Yb_mat,opflag_mat, tau_mat,theta_mat,mid_col_index, K, 1);
[p0DH, atmVar_guessDH, atmSkew_guessDH] = InitialGuess(vol0,S0, Yt_mat0, Yb_mat0, tau_mat0, K0, Yt_mat, Yb_mat,opflag_mat, tau_mat,theta_mat,mid_col_index, K, 2);

% InitialGuess.m returns variance/skew only -- curvature comes from
% repricing p0SH/p0DH and taking the same central difference (ATM_curves).
[~, ~, curvATM_guessSH] = ATM_curves(p0SH, tau_mat,tau_mat0, K,K0,  theta_mat, S0, Yb_mat, Yt_mat,Yb_mat0, Yt_mat0, 1, 0, opflag_mat, mid_col_index);
[~, ~, curvATM_guessDH] = ATM_curves(p0DH, tau_mat,tau_mat0, K,K0,  theta_mat, S0, Yb_mat, Yt_mat,Yb_mat0, Yt_mat0, 2, 0, opflag_mat, mid_col_index);

%% Initial guess plot

h_var = figure('Color', 'w', 'Name', 'ATM Variance');
hold on;
all_vars = [atmVar_market(:); atmVar_guessSH(:); atmVar_guessDH(:)];
min_x = min(tau); max_x = max(tau);
min_y = min(all_vars); max_y = max(all_vars);
dx = (max_x - min_x) * 0.05; if dx == 0, dx = 0.05; end
dy = (max_y - min_y) * 0.05; if dy == 0, dy = 0.05; end
plot(tau, atmVar_market, '-ro', ...
    'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'r', ...
    'DisplayName', 'Market');
plot(tau, atmVar_guessSH, '--gs', ...
    'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'g', ...
    'DisplayName', 'Heston');
plot(tau, atmVar_guessDH, '-.^b', ...
    'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'b', ...
    'DisplayName', 'Double Heston');
grid on; box on;
xlim([0, max_x + dx]);
xticks(0:tau(end));
yticks(linspace(0.004,0.006, 5));
ylim([min_y - dy, max_y + dy]);
set(gca, 'FontSize', 12);
xlabel('\tau/y', 'FontWeight', 'bold','FontSize',12);
ylabel('v_{ATM}', 'FontWeight','bold', 'FontSize',12);

title('ATM variance', ...
    'FontSize', 14, 'FontWeight', 'bold');
legend('Location', 'northwest');
hold off;


h_skew = figure('Color', 'w', 'Name', 'ATM Skew');
hold on;
all_skew = [skewVar_market(:); atmSkew_guessSH(:); atmSkew_guessDH(:)];
min_y = min(all_skew); max_y = max(all_skew);
dy = (max_y - min_y) * 0.05; if dy == 0, dy = 0.05; end
plot(tau, skewVar_market, '-ro', ...
    'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'r', ...
    'DisplayName', 'Market');
plot(tau, atmSkew_guessSH, '--gs', ...
    'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'g', ...
    'DisplayName', 'Heston');
plot(tau, atmSkew_guessDH, '-.^b', ...
    'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'b', ...
    'DisplayName', 'Double Heston');
grid on; box on;
xlim([0, max_x + dx]);
ylim([min_y - dy, max_y + dy]);
title('ATM skew', ...
    'FontSize', 14, 'FontWeight', 'bold');
xticks(0:tau(end));
yticks(linspace(-0.016,-0.004, 5));
set(gca, 'FontSize', 12);
xlabel('\tau/y', 'FontWeight', 'bold');
ylabel('\psi_{ATM}', 'FontWeight', 'bold');
legend('Location', 'northwest');
hold off;


h_curv = figure('Color', 'w', 'Name', 'ATM Curvature');
hold on;
all_curv = [curvVar_market(:); curvATM_guessSH; curvATM_guessDH];
min_y = min(all_curv); max_y = max(all_curv);
dy = (max_y - min_y) * 0.05; if dy == 0, dy = 0.05; end
plot(tau, curvVar_market, '-ro', ...
    'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'r', ...
    'DisplayName', 'Market');
plot(tau, curvATM_guessSH, '--gs', ...
    'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'g', ...
    'DisplayName', 'Heston');
plot(tau, curvATM_guessDH, '-.^b', ...
    'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'b', ...
    'DisplayName', 'Double Heston');
grid on; box on;
xlim([0, max_x + dx]);
xticks(0:tau(end));
ylim([min_y - dy, max_y + dy]);
yticks(linspace(min_y - dy, max_y + dy, numel(xticks)));
title('ATM curvature', ...
    'FontSize', 14, 'FontWeight', 'bold');
set(gca, 'FontSize', 12);
xlabel('\tau/y', 'FontWeight', 'bold','FontSize',12);
ylabel('ATM variance curvature', 'FontWeight', 'bold', 'FontSize', 12);
legend('Location', 'northeast');
hold off;

%% Export figures (same convention as Contourplot/plot_single.m)
if ~exist('ATMoutput', 'dir')
    mkdir('ATMoutput');
end
figure(h_var);  print('-dpng', '-r300', 'ATMoutput/ATM_variance.png');  savefig('ATMoutput/ATM_variance.fig');
figure(h_skew); print('-dpng', '-r300', 'ATMoutput/ATM_skew.png');      savefig('ATMoutput/ATM_skew.fig');
figure(h_curv); print('-dpng', '-r300', 'ATMoutput/ATM_curvature.png'); savefig('ATMoutput/ATM_curvature.fig');
