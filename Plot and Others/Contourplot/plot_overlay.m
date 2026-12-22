% Draws the price and volatility loss contours overlaid on the same
% axes -- both use the default colormap (graded by level, no fixed
% colour), distinguished only by line style: price dashed, vol solid,
% same convention as plot_single.m -- plus the shared Best/Educated
% guess markers and two distinct Optimised markers (blue = price
% optimum, red = vol optimum). Used by make_contour_pair.m when
% plot_mode = 'both' and layout_mode = 'overlay'. save_name is used to
% save the figure to output/<save_name>.png/.fig (folder created if
% missing).
function plot_overlay(X, Y, Zfiltr_price, Zfiltr_vol, best_xy, guess_xy, opt_price_xy, opt_vol_xy, xlab, ylab, ttl, xt, yt, legend_loc, save_name)
    figure('Color','w'); hold on
    [~, h_price] = contour(X, Y, Zfiltr_price, 25, 'LineWidth', 1.2, 'LineStyle', '--');
    [~, h_vol]   = contour(X, Y, Zfiltr_vol,   25, 'LineWidth', 1.2, 'LineStyle', '-');
    h_best      = plot(best_xy(1),      best_xy(2),      'o', 'MarkerSize', 10, 'LineWidth', 2, 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k');
    h_guess     = plot(guess_xy(1),     guess_xy(2),     'p', 'MarkerSize', 10, 'LineWidth', 2, 'MarkerFaceColor', 'none',    'MarkerEdgeColor', 'k');
    h_opt_price = plot(opt_price_xy(1), opt_price_xy(2), 'h', 'MarkerSize', 10, 'LineWidth', 2, 'MarkerFaceColor', 'b',       'MarkerEdgeColor', 'b');
    h_opt_vol   = plot(opt_vol_xy(1),   opt_vol_xy(2),   'h', 'MarkerSize', 10, 'LineWidth', 2, 'MarkerFaceColor', 'none',    'MarkerEdgeColor', 'r');
    grid on; box on
    xlabel(xlab, 'FontWeight', 'bold');
    ylabel(ylab, 'FontWeight', 'bold');
    set(gca, 'FontSize', 12);
    if isempty(xt)
        x_limits = xlim; xticks(linspace(x_limits(1), x_limits(2), 5));
    else
        xticks(xt);
    end
    if isempty(yt)
        y_limits = ylim; yticks(linspace(y_limits(1), y_limits(2), 5));
    else
        yticks(yt);
    end
    title(ttl, 'FontSize', 14, 'FontWeight', 'bold');
    legend([h_price, h_vol, h_best, h_guess, h_opt_price, h_opt_vol], ...
        {'f_{loss}(V(\theta)/\nu)', 'f_{loss}(\sigma(\theta))', 'Best random guess', 'Educated guess', ...
         'Optimised, V(\theta_{opt})/\nu', 'Optimised, \sigma(\theta_{opt})'}, ...
        'Location', legend_loc);

    if ~exist('output', 'dir')
        mkdir('output');
    end
    print('-dpng', '-r300', ['output/' save_name '.png']);
    savefig(['output/' save_name '.fig']);

    hold off
end
