% Vega-weighted option price surface -- meant to run after DataProcess.m
% (needs V0, vega0, tau, delta_put, selected_date, plot_dataprep in
% the workspace). Builds its own delta-based X,Y meshgrid (same as
% DataProcess.m's volatility-surface plot) instead of reusing the
% workspace's X, which by this point in the pipeline has been
% overwritten by DataProcess.m with log-moneyness (a different scale),
% causing the delta-axis ticks below to misalign with the data.
% Uses its own variable (V0_vega) and its own output filename, so it
% never overwrites the raw-price V0/plot that DataProcess.m itself
% produces.
V0_vega = V0./vega0;
[X_delta, Y_delta] = meshgrid(-delta_put, tau);
figure('Name', 'EURUSD vega-weighted option price surface', 'Color', 'w');
set(gcf, 'Units', 'inches', 'Position', [0 0 8 6]);
hold on;
min_z = min(V0_vega(:)); max_z = max(V0_vega(:));
dz = (max_z - min_z) * 0.05; if dz == 0, dz = 0.05; end
mesh(X_delta, Y_delta, V0_vega, 'FaceAlpha', 0.5, 'LineWidth', 1.5);
grid on; box on; view(40, 25); rotate3d on;
zlim([min_z , max_z + dz]);
xlabel('\Delta_{BS}', 'FontWeight', 'bold');
ylabel('\tau/y', 'FontWeight', 'bold');
zlabel('V/\nu', 'FontWeight', 'bold');
zticks(linspace(0, max(zlim), 5));
xticks([0.05, 0.1, 0.15, 0.25, 0.35, 0.5, 0.65, 0.75, 0.85, 0.9, 0.95]);
xticklabels({'-0.05','','-0.15','-0.25','-0.35','ATM','0.35','0.25','0.15','','0.05'});
set(gca, 'FontSize', 12);
title('EUR/USD vega-weighted option price ' + string(selected_date), 'FontSize', 14, 'FontWeight', 'bold');
script_dir = fileparts(mfilename('fullpath'));
outdir = fullfile(script_dir, 'output');
if ~exist(outdir, 'dir'), mkdir(outdir); end
exportgraphics(gcf, fullfile(outdir, 'EURUSD_price_surface_vega_weighted.png'), 'Resolution', 300);
savefig(fullfile(outdir, 'EURUSD_price_surface_vega_weighted.fig'));
hold off;

