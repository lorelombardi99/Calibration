% Recomputes the PURE (non-regularised) price and volatility loss at the
% educated initial guess theta_0, for both Heston (N=1) and double Heston
% (N=2), using exactly the same formulas Calibrator.m uses to report
% error_prices/error_vols for p_opt (lines ~262-269 of Calibrator.m):
%
%   error_prices = sqrt( sum( (V_model(:)-V(:)).^2 ./ vega(:).^2 ) / numel(V_model) )
%   error_vols   = sqrt( sum( (vol_model(:)-vol0(:)).^2 )          / numel(vol_model) )
%
% This exists because the theta_0 column of Tables 3/4 in the paper does
% not match what Figures 5/6 show for the same educated guess: the
% figures plot the pure loss above, but the table's theta_0 column looks
% like it may have been read off the REGULARISED objective f_EN = f_loss
% + alpha*norm(p,2)^2 (see objfun_and_constraints_price.m line 14) instead
% -- theta_0 sits farther from the optimum than p_opt, so its raw
% parameter norm, and hence the Tikhonov penalty, is larger, which would
% inflate exactly the theta_0 entries and not the optimum ones (matching
% what the paper currently shows: p_opt matches across sources, theta_0
% doesn't). This script computes the theta_0 loss the same "pure", no-
% regularisation way p_opt's is computed, so the two are comparable.
%
% Requires tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, V, vega, vol0,
% opflag_mat, mid_col_index already in the workspace (i.e. run after
% LoadMarketData/DataProcess), exactly like Calibrator.m itself.
%
% pricer lives in Function/, three levels up from here -- add it
% to the path regardless of MATLAB's current folder (same pattern as
% losscomp.m/Price_vegaweighted.m in this same folder).
script_dir = fileparts(mfilename('fullpath'));
addpath(fullfile(script_dir, '..', '..', '..', 'Function'));

% p_guess_1/p_guess_2 loaded directly (full precision) from the saved
% .mat of the "without constraints" price calibration runs (Res_4_11/
% H_V_NC.mat, DH_V_NC.mat; same source already used in
% contourplot_test.m/random_start.m), so this stays in sync automatically
% if those runs are redone.
guess1_tmp = load(fullfile(script_dir, '..', '..', '..', 'Res_4_11', 'H_V_NC.mat'), 'p0');
p_guess_1  = guess1_tmp.p0(:)';  % kappa, vbar, sigma, rho, v0
guess2_tmp = load(fullfile(script_dir, '..', '..', '..', 'Res_4_11', 'DH_V_NC.mat'), 'p0');
p_guess_2  = guess2_tmp.p0(:)';
% Fallback snapshot if Res_4_11/*.mat is not available:
% p_guess_1 = [ 0.586393,  0.007005,  0.117069, -0.271436,  0.003673];
% p_guess_2 = [0.112407, 0.572204,  0.009275, 0.003724,  0.066420, 0.113170,  0.286570, -0.484450,  0.000383, 0.003476];

for N = [1, 2]
    if N == 1
        p_guess = p_guess_1(:);
    else
        p_guess = p_guess_2(:);
    end

    V_model = pricer(p_guess, tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, N, 0); % deterministic rates
    vol_model = blsimpv(S0, K, Yt_mat, tau_mat, V_model, 'Yield', Yb_mat, 'Class', opflag_mat);
    vol_model = [ vol_model(:,1:mid_col_index-1) ...
                  (vol_model(:,mid_col_index) + vol_model(:,mid_col_index+1))/2 ...
                  vol_model(:,mid_col_index+2:end)];

    % Pure (non-regularised) errors -- identical formulas to Calibrator.m's
    % error_prices/error_vols for p_opt, just evaluated at p_guess instead.
    eps_V_theta0     = sqrt(sum(((V_model(:) - V(:)).^2) ./ (vega(:).^2)) / numel(V_model));
    eps_sigma_theta0 = sqrt(sum((vol_model(:) - vol0(:)).^2) / numel(vol_model));

    if N == 1
        model_label = 'Heston';
    else
        model_label = 'double Heston';
    end
    fprintf('\n=== N = %d (%s) ===\n', N, model_label);
    fprintf('eps_V(theta_0)     = %.5f  (x1e-3: %.5f)\n', eps_V_theta0, eps_V_theta0*1e3);
    fprintf('eps_sigma(theta_0) = %.5f  (x1e-3: %.5f)\n', eps_sigma_theta0, eps_sigma_theta0*1e3);
end
