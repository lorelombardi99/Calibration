% Reprice p0 (whatever parameter vector is currently in the workspace)
% for double Heston (N = 2) and print the same price/vol RMSE-MAE-MAPE
% errors Calibrator.m's own "STEP 2 ERRORS" block reports for p_opt --
% a quick way to check one specific parameter vector's fit without
% rerunning the whole Calibrator.m.
%
% Requires p0, tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, opflag_mat,
% mid_col_index, V, vega, vol0 already in the workspace.

V_model = pricer(p0, tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, 2, 0); % deterministic rates
vol_model = blsimpv(S0, K, Yt_mat, tau_mat, V_model, 'Yield', Yb_mat, 'Class', opflag_mat);
vol_model = [vol_model(:,1:mid_col_index-1) ...
             (vol_model(:,mid_col_index) + vol_model(:,mid_col_index+1))/2 ...
             vol_model(:,mid_col_index+2:end)];

%% --- STEP 2 ERRORS ---
% Prices
error_prices = sqrt(sum(((V_model(:) - V(:)).^2) ./ (vega(:).^2)) / numel(V_model))
error_prices_mae = mean(abs(V_model(:) - V(:)));
error_prices_mape = mean(abs((V_model(:) - V(:)) ./ V(:))) * 100;

% Volatilities
error_vols = sqrt(sum((vol_model(:) - vol0(:)).^2) / numel(vol_model))
error_vols_mae = mean(abs(vol_model(:) - vol0(:)));
error_vols_mape = mean(abs((vol_model(:) - vol0(:)) ./ vol0(:))) * 100;
