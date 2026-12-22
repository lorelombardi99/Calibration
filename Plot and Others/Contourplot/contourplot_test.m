% Loss-landscape contour plots for the Heston and double Heston models,
% on the price objective (objfun_prices, vega-normalised RMSE), on the
% volatility objective (objfun_pvol, implied-vol RMSE), or both.
%
% For a few interesting parameter pairs (rho vs sigma, vbar vs kappa,
% one pair per volatility factor), this script sweeps a 2D grid around
% the calibrated point while holding every other parameter fixed at its
% optimised value, evaluates the selected objective(s) at each grid
% point, and draws the resulting loss surface as a contour plot. Up to
% four reference points are marked on top of each contour:
%   - "Best random guess"  (p_best):   the lowest-loss point found by a
%     pure random search over the parameter space (see random_start.m).
%   - "Educated guess"     (p_guess):  the initial guess produced by the
%     ATM-variance/skew fit (grid search), identical for the price and
%     volatility calibrations since both start from the same guess.
%   - "Optimised (price)"  (p_opt_price): the fmincon optimum when
%     calibrating on prices.
%   - "Optimised (vol)"    (p_opt_vol):   the fmincon optimum when
%     calibrating on implied volatilities.
% p_guess/p_opt_price/p_opt_vol below are loaded directly (full
% precision) from the "without constraints" calibration .mat files in
% "Res_4_11/" (new pricer + moment condition, implied EUR rates):
% Res_4_11/H_V_NC.mat, Res_4_11/H_vol_NC.mat, Res_4_11/DH_V_NC.mat,
% Res_4_11/DH_vol_NC.mat; they stay in sync automatically if those
% runs are redone (same filenames), no re-copying needed.
% p_best is loaded directly from Random/output2/random_search_heston.mat
% and random_search_double_heston.mat (the full workspace saved at the
% end of random_start_2.m), not copied by hand, so the figures stay in
% sync with whatever random search was last run.
%
% Each pair is computed once with compute_contour_grid.m (which also
% saves the grid + reference points to output/Z_<pair_name>.mat) and
% then drawn with plot_contour_pair.m -- to redraw a figure later
% without recomputing, use replot_contour.m instead of re-running this
% script.
%
% Requires tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, V, vega, vol0,
% opflag_mat, mid_col_index already in the workspace (i.e. run after
% LoadMarketData/DataProcess).
%
% pricer lives in Function/, two levels up from here -- add it to
% the path regardless of MATLAB's current folder (same pattern as
% recompute_theta0_loss.m), so the single, up-to-date copy of the pricer
% is used instead of a local duplicate.
script_dir = fileparts(mfilename('fullpath'));
addpath(fullfile(script_dir, '..', '..', 'Function'));

%% Configuration -- edit these two lines and re-run
plot_mode   = 'both';     % 'price' | 'vol' | 'both' -- which loss surface(s) to contour
layout_mode = 'overlay';  % 'separate' | 'overlay'   -- only used when plot_mode = 'both':
                           % 'separate' draws one figure per objective,
                           % 'overlay' draws both contour surfaces on the same axes.

%% Reference parameters (Heston, N = 1)
% Loaded directly (full precision) from the saved .mat of each NC
% calibration run (Res_4_11/H_V_NC.mat, H_vol_NC.mat; grid
% search + fmincon, no constraints, implied EUR rates). p0 is the same
% grid-search guess in both files.
guess_1       = load(fullfile('..','..','Res_4_11','H_V_NC.mat'), 'p0');
p_guess_1     = guess_1.p0(:)';  % kappa, vbar, sigma, rho, v0
optprice_1    = load(fullfile('..','..','Res_4_11','H_V_NC.mat'), 'p_opt');
p_opt_price_1 = optprice_1.p_opt(:)';
optvol_1      = load(fullfile('..','..','Res_4_11','H_vol_NC.mat'), 'p_opt');
p_opt_vol_1   = optvol_1.p_opt(:)';
% Fallback snapshot if Res_4_11/*.mat is not available (e.g. a
% GitHub clone without that folder): uncomment and use this instead of
% the three load() calls above.
% p_guess_1     = [ 0.586393,  0.007005,  0.117069, -0.271436,  0.003673];
% p_opt_price_1 = [ 0.558715,  0.008676,  0.124042, -0.315883,  0.004021];
% p_opt_vol_1   = [ 0.556335,  0.008699,  0.124289, -0.314380,  0.004024];
best_1   = load(fullfile('..','Random','output2','random_search_heston.mat'), 'p_best');
p_best_1 = best_1.p_best(:)';  % from random_start_2.m (N=1)
% Fallback snapshot if random_search_heston.mat is not available (e.g. a
% GitHub clone without the Random/output2/ files): uncomment and use
% this instead of the load() above.
% p_best_1 = [ 2.667668,  0.006835,  0.304436, -0.349055,  0.003589];

%% Reference parameters (double Heston, N = 2)
% Layout: [kappa1 kappa2  vbar1 vbar2  sigma1 sigma2  rho1 rho2  v0_1 v0_2]
% Loaded directly (full precision) from the saved .mat of each NC
% calibration run (Res_4_11/DH_V_NC.mat, DH_vol_NC.mat; grid
% search + fmincon, no constraints, implied EUR rates). p0 is the same
% grid-search guess in both files.
guess_2       = load(fullfile('..','..','Res_4_11','DH_V_NC.mat'), 'p0');
p_guess_2     = guess_2.p0(:)';
optprice_2    = load(fullfile('..','..','Res_4_11','DH_V_NC.mat'), 'p_opt');
p_opt_price_2 = optprice_2.p_opt(:)';
optvol_2      = load(fullfile('..','..','Res_4_11','DH_vol_NC.mat'), 'p_opt');
p_opt_vol_2   = optvol_2.p_opt(:)';
% Fallback snapshot if Res_4_11/*.mat is not available (e.g. a
% GitHub clone without that folder): uncomment and use this instead of
% the three load() calls above.
% p_guess_2     = [0.112407, 0.572204,  0.009275, 0.003724,  0.066420, 0.113170,  0.286570, -0.484450,  0.000383, 0.003476];
% p_opt_price_2 = [0.044421, 0.602023,  0.010132, 0.006803,  0.050692, 0.126771,  0.298422, -0.390218,  0.000299, 0.003837];
% p_opt_vol_2   = [0.044973, 0.590038,  0.010132, 0.006860,  0.050417, 0.125565,  0.302681, -0.384956,  0.000246, 0.003902];
best_2   = load(fullfile('..','Random','output2','random_search_double_heston.mat'), 'p_best');
p_best_2 = best_2.p_best(:)';  % from random_start_2.m (N=2)
% Fallback snapshot if random_search_double_heston.mat is not available
% (e.g. a GitHub clone without the Random/output2/ files): uncomment
% and use this instead of the load() above.
% p_best_2 = [ 1.192001,  3.361510,  0.000528,  0.005704,  0.030378,  0.471045, -0.078596, -0.309032,  0.000224,  0.002770];

%% Common arguments for the two objective functions
args_price = {tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat};                        % + N, V, vega
args_vol   = {tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat};                        % + N, opflag_mat, mid_col_index, vol0

N = 1;
%% Contour plot: rho vs sigma (Heston, N = 1)
% (rho, sigma) at the 4 reference points: guess (-0.2715, 0.1171),
% opt price (-0.3159, 0.1241), opt vol (-0.3144, 0.1243),
% best (-0.3491, 0.3044)
rho_vals = -0.55:0.025:-0.15;
sigma_vals = 0.08:0.0125:0.33;
S = compute_contour_grid('heston_rho_sigma', 4, 3, rho_vals, sigma_vals, ...
    p_opt_price_1, p_opt_vol_1, p_best_1, p_guess_1, 1, ...
    args_price, {N, V, vega}, args_vol, {N, opflag_mat, mid_col_index, vol0}, ...
    0.015, 0.015, ...
    '\rho', '\sigma_{v}', 'Heston', [-0.55,-0.45,-0.35,-0.25,-0.15], [0.08,0.14,0.20,0.26,0.32], 'northeast', ...
    plot_mode, true);
plot_contour_pair(S, plot_mode, layout_mode);

%% Contour plot: vbar vs kappa (Heston, N = 1)
% (kappa, vbar) at the 4 reference points: guess (0.5864, 0.0070),
% opt price (0.5587, 0.0087), opt vol (0.5563, 0.0087),
% best (2.6677, 0.0068)
kappa_vals = 0.4:0.075:2.8;
vbar_vals  = 0.0065:0.0005:0.010;
S = compute_contour_grid('heston_kappa_vbar', 1, 2, kappa_vals, vbar_vals, ...
    p_opt_price_1, p_opt_vol_1, p_best_1, p_guess_1, 1, ...
    args_price, {N, V, vega}, args_vol, {N, opflag_mat, mid_col_index, vol0}, ...
    0.025, 0.05, ...
    '\kappa', ['v' char(773)], 'Heston', linspace(0.4,2.8,5), linspace(0.0065,0.010,5), 'northeast', ...
    plot_mode, false);
plot_contour_pair(S, plot_mode, layout_mode);

N = 2;
%% Contour plot: rho1 vs sigma1 (double Heston, N = 2)
% (rho1, sigma1) at the 4 reference points: guess (0.2866, 0.0664),
% opt price (0.2983, 0.0507), opt vol (0.3025, 0.0505),
% best (-0.0786, 0.0304)
rho_vals   = -0.15:0.025:0.35;
sigma_vals = 0.02:0.005:0.08;
S = compute_contour_grid('dh_rho1_sigma1', 7, 5, rho_vals, sigma_vals, ...
    p_opt_price_2, p_opt_vol_2, p_best_2, p_guess_2, 2, ...
    args_price, {N, V, vega}, args_vol, {N, opflag_mat, mid_col_index, vol0}, ...
    0.005, 0.05, ...
    '\rho_1', '\sigma_1', 'Double Heston', [-0.10,0.00,0.10,0.20,0.30], [0.020,0.035,0.050,0.065,0.080], 'northwest', ...
    plot_mode, false, true);  
plot_contour_pair(S, plot_mode, layout_mode);


%% Contour plot: rho2 vs sigma2 (double Heston, N = 2)
% (rho2, sigma2) at the 4 reference points: guess (-0.4845, 0.1132),
% opt price (-0.3900, 0.1268), opt vol (-0.3848, 0.1256),
% best (-0.3090, 0.4710) -- sigma2 range kept wide because of best
rho_vals   = -0.5:0.01:-0.3;
sigma_vals = 0.08:0.0125:0.5;
S = compute_contour_grid('dh_rho2_sigma2', 8, 6, rho_vals, sigma_vals, ...
    p_opt_price_2, p_opt_vol_2, p_best_2, p_guess_2, 2, ...
    args_price, {N, V, vega}, args_vol, {N, opflag_mat, mid_col_index, vol0}, ...
    0.03, 0.05, ...
    '\rho_2', '\sigma_2', 'Double Heston', [-0.50,-0.45,-0.40,-0.35,-0.30], [0.10,0.20,0.30,0.40,0.50], 'northwest', ...
    plot_mode, false, true);
plot_contour_pair(S, plot_mode, layout_mode);

%% Contour plot: vbar1 vs kappa1 (double Heston, N = 2)
% (kappa1, vbar1) at the 4 reference points: guess (0.1124, 0.0093),
% opt price (0.0444, 0.0101), opt vol (0.0450, 0.0101),
% best (1.1920, 0.0005) -- range kept wide on purpose: best sits far
% from guess/opt along the near-flat kappa1*vbar1 trough (see the
% identifiability discussion), narrowing would hide that.
kappa_vals = 0:0.02:2.5;
vbar_vals  = 0:0.001:0.015;
S = compute_contour_grid('dh_kappa1_vbar1', 1, 3, kappa_vals, vbar_vals, ...
    p_opt_price_2, p_opt_vol_2, p_best_2, p_guess_2, 2, ...
    args_price, {N, V, vega}, args_vol, {N, opflag_mat, mid_col_index, vol0}, ...
    0.075, 0.05, ...
    '\kappa_1', ['v' char(773) '_1'], 'Double Heston', [0,0.5,1.0,1.5,2.0], [0.000,0.003,0.006,0.009,0.012], 'northeast', ...
    plot_mode, false);
plot_contour_pair(S, plot_mode, layout_mode);

%% Contour plot: vbar2 vs kappa2 (double Heston, N = 2)
% (kappa2, vbar2) at the 4 reference points: guess (0.5722, 0.0037),
% opt price (0.6021, 0.0068), opt vol (0.5901, 0.0069),
% best (3.3615, 0.0057) -- kappa2 range kept wide because of best
kappa_vals = 0.4:0.05:3.6;
vbar_vals  = 0.002:0.0005:0.009;
S = compute_contour_grid('dh_kappa2_vbar2', 2, 4, kappa_vals, vbar_vals, ...
    p_opt_price_2, p_opt_vol_2, p_best_2, p_guess_2, 2, ...
    args_price, {N, V, vega}, args_vol, {N, opflag_mat, mid_col_index, vol0}, ...
    0.05, 0.05, ...
    '\kappa_2', ['v' char(773) '_2'], 'Double Heston', [0.4,1.2,2.0,2.8,3.6], [0.0020,0.0035,0.0050,0.0065,0.0080], 'northeast', ...
    plot_mode, false);
plot_contour_pair(S, plot_mode, layout_mode);
