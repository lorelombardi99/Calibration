% Plain (unconstrained, unregularised) volatility objective, used only to
% evaluate the loss landscape for the contour plots in contourplot_test.m
% -- same Black-Scholes implied-vol RMSE as nonlcon_vols_check.m (its
% f/vol_model block), but without any no-arbitrage constraints, since
% here we only need f(p) on a grid of parameter values, not an
% optimisation.
%
% Unlike nonlcon_vols_check.m, failed blsimpv inversions are NOT forced
% to a near-zero placeholder vol (1e-06): away from the calibrated
% region, many (kappa,vbar,sigma,rho,v0) grid points produce prices with
% no valid Black-Scholes implied vol, and forcing those to 1e-06 (vs.
% market vols of order 0.05-0.4) would inject a huge fake error into the
% RMSE. Instead, failed entries are excluded from the mean; if more than
% half of the tau/K grid fails for a given parameter point, the whole
% point is reported as NaN (too few surviving entries to trust the
% average) and is then capped/interpolated over by eval_grid.m, exactly
% like any other outlier.
function f = objfun_pvol(p, tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, N, opflag_mat, mid_col_index, vol0)

    % Discard grid points for which the pricer's moments are not finite up
    % to the longest maturity (see momentConstraint.m): the pricer itself
    % would not be accurate there, so the loss value is meaningless, not
    % just large. Returning NaN lets eval_grid.m's existing cap+fillmissing
    % step interpolate over it exactly like any other outlier.
    if any(momentConstraint(p(:), N, max(tau_mat(:))) > 0)
        f = NaN;
        return
    end

    V_model = pricer(p, tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, N, 0); % deterministic rates
    V_model(isnan(V_model) | V_model < 0) = 1e-06;

    vol_model = blsimpv(S0, K, Yt_mat, tau_mat, V_model, 'Yield', Yb_mat, 'Class', opflag_mat);
    vol_model = [vol_model(:,1:mid_col_index-1) ...
                 (vol_model(:,mid_col_index)+vol_model(:,mid_col_index+1))/2 ...
                  vol_model(:,mid_col_index+2:end)];

    valid = ~isnan(vol_model(:));
    f = sqrt(mean((vol_model(valid) - vol0(valid)).^2));


end
