% Plots a contour pair from a struct S (as produced by
% compute_contour_grid.m, either fresh or reloaded from
% output/Z_<pair_name>.mat) -- price only, vol only, or both
% (side-by-side or overlaid), independently of how S was obtained.
% plot_mode/layout_mode must be compatible with what S actually
% contains (e.g. plot_mode = 'vol' requires S.Zfiltr_vol to exist).
%
% Dashed vs. solid only distinguishes the two surfaces when both are
% shown (plot_mode = 'both'); showing price or vol alone always uses a
% solid line, since there is nothing to distinguish it from.
function plot_contour_pair(S, plot_mode, layout_mode)

    if strcmp(plot_mode, 'price')
        plot_single(S.X, S.Y, S.Zfiltr_price, 'f_{loss}(V(\theta)/\nu)', '-', ...
            S.best_xy, S.guess_xy, S.opt_price_xy, S.xlab, S.ylab, S.ttl, S.xt, S.yt, S.legend_loc, [S.pair_name '_price']);

    elseif strcmp(plot_mode, 'vol')
        plot_single(S.X, S.Y, S.Zfiltr_vol, 'f_{loss}(\sigma(\theta))', '-', ...
            S.best_xy, S.guess_xy, S.opt_vol_xy, S.xlab, S.ylab, S.ttl, S.xt, S.yt, S.legend_loc, [S.pair_name '_vol']);

    else % 'both'
        if strcmp(layout_mode, 'overlay')
            plot_overlay(S.X, S.Y, S.Zfiltr_price, S.Zfiltr_vol, ...
                S.best_xy, S.guess_xy, S.opt_price_xy, S.opt_vol_xy, S.xlab, S.ylab, S.ttl, S.xt, S.yt, S.legend_loc, [S.pair_name '_overlay']);
        else % 'separate'
            plot_single(S.X, S.Y, S.Zfiltr_price, 'f_{loss}(V(\theta)/\nu)', '--', ...
                S.best_xy, S.guess_xy, S.opt_price_xy, S.xlab, S.ylab, S.ttl, S.xt, S.yt, S.legend_loc, [S.pair_name '_price']);
            plot_single(S.X, S.Y, S.Zfiltr_vol, 'f_{loss}(\sigma(\theta))', '-', ...
                S.best_xy, S.guess_xy, S.opt_vol_xy, S.xlab, S.ylab, S.ttl, S.xt, S.yt, S.legend_loc, [S.pair_name '_vol']);
        end
    end
end
