% Computes the loss grid(s) for one (x-parameter, y-parameter) contour
% pair -- price objective, volatility objective, or both, depending on
% plot_mode -- and saves everything needed to plot it later to
% output/Z_<pair_name>.mat. Does NOT plot anything; pass the returned
% struct S to plot_contour_pair.m (fresh) or reload it with
% replot_contour.m (later, without recomputing).
%
% idx_x/idx_y are indices into the N-dependent parameter vector.
% cap_price/cap_vol are the outlier-capping thresholds (loss values
% above these are treated as unstable/degenerate grid points and
% interpolated over by eval_grid.m; see objfun_prices.m and
% contourplot3.m for the price ones already tuned by hand -- the
% volatility ones are untested starting points).
function S = compute_contour_grid(pair_name, idx_x, idx_y, x_vals, y_vals, ...
    p_opt_price, p_opt_vol, p_best, p_guess, N, ...
    args_price, extra_price, args_vol, extra_vol, ...
    cap_price, cap_vol, ...
    xlab, ylab, ttl, xt, yt, legend_loc, ...
    plot_mode, verbose, smooth)

    if nargin < 25
        smooth = false;
    end

    [X, Y] = meshgrid(x_vals, y_vals);

    do_price = ismember(plot_mode, {'price','both'});
    do_vol   = ismember(plot_mode, {'vol','both'});

    S = struct('pair_name', pair_name, 'X', X, 'Y', Y, ...
        'best_xy', [p_best(idx_x), p_best(idx_y)], ...
        'guess_xy', [p_guess(idx_x), p_guess(idx_y)], ...
        'xlab', xlab, 'ylab', ylab, 'ttl', ttl, 'xt', xt, 'yt', yt, 'legend_loc', legend_loc);

    if do_price
        S.Zfiltr_price = eval_grid(idx_x, idx_y, x_vals, y_vals, p_opt_price, N, ...
            @objfun_prices, args_price, extra_price, cap_price, verbose, smooth);
        S.opt_price_xy = [p_opt_price(idx_x), p_opt_price(idx_y)];
    end
    if do_vol
        S.Zfiltr_vol = eval_grid(idx_x, idx_y, x_vals, y_vals, p_opt_vol, N, ...
            @objfun_pvol, args_vol, extra_vol, cap_vol, false, smooth);
        S.opt_vol_xy = [p_opt_vol(idx_x), p_opt_vol(idx_y)];
    end

    if ~exist('output', 'dir')
        mkdir('output');
    end
    save(['output/Z_' pair_name '.mat'], '-struct', 'S');
end
