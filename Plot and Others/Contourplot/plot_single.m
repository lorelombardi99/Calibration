% Draws one loss-landscape contour with the three usual reference
% points (Best random guess / Educated guess / Optimised). Used by
% make_contour_pair.m when plot_mode is 'price' or 'vol', and for each
% half of 'both'+'separate'. line_style is '--' for the price surface
% and '-' for the volatility surface, kept consistent with
% plot_overlay.m so the two look the same whether shown separately or
% overlaid; contour colouring is left to the default colormap (graded
% by level) in both cases. save_name is used to save the figure to
% output/<save_name>.png/.fig (folder created if missing).
function plot_single(X, Y, Zfiltr, contour_label, line_style, best_xy, guess_xy, opt_xy, xlab, ylab, ttl, xt, yt, legend_loc, save_name)
    figure('Color','w'); hold on
    [~, h_cont] = contour(X, Y, Zfiltr, 25, 'LineWidth', 1.2, 'LineStyle', line_style);
    h_best  = plot(best_xy(1),  best_xy(2),  'o', 'MarkerSize', 10, 'LineWidth', 2, 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k');
    h_guess = plot(guess_xy(1), guess_xy(2), 'p', 'MarkerSize', 10, 'LineWidth', 2, 'MarkerFaceColor', 'none',   'MarkerEdgeColor', 'k');
    h_opt   = plot(opt_xy(1),   opt_xy(2),   'h', 'MarkerSize', 10, 'LineWidth', 2, 'MarkerFaceColor', 'k',      'MarkerEdgeColor', 'k');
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
    legend([h_cont, h_best, h_guess, h_opt], ...
        {contour_label, 'Best random guess', 'Educated guess', 'Optimised'}, ...
        'Location', legend_loc);

    if ~exist('output', 'dir')
        mkdir('output');
    end
    print('-dpng', '-r300', ['output/' save_name '.png']);
    savefig(['output/' save_name '.fig']);

    hold off
end
