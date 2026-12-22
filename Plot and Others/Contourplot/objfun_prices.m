% Plain (unconstrained, unregularised) price objective, used only to
% evaluate the loss landscape for the contour plots in contourplot3.m --
% same vega-normalised RMSE as objfun_and_constraints_price.m, but
% without the elastic-net penalty (alpha = 0) and without any
% no-arbitrage constraints, since here we only need f(p) on a grid of
% parameter values, not an optimisation.
function f = objfun_prices(p, tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, N, V, vega)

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
    f_loss = sqrt(sum(((V_model(:) - V(:)).^2) ./ (vega(:).^2)) / numel(V_model));
    alpha = 0;
    ratio = 0;
    f_EN = f_loss + alpha * (ratio * norm(p, 1) + (1 - ratio) * norm(p, 2)^2);
    f = f_EN;

end