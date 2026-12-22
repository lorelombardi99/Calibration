% Price-loss vs vol-loss comparison surface, for a single calibrated
% parameter vector p_opt -- three figures: (1) both loss surfaces as
% overlaid meshes, (2) the same two losses as a 3D stem/scatter plot
% (one vertical dashed line per grid point, up to its own loss value),
% (3) the surface of their difference (price loss minus vol loss).
%
% Requires p_opt, N, tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat,
% opflag_mat, mid_col_index, V0, vega0, vol0, tau, delta_put already in
% the workspace (i.e. run after LoadMarketData/DataProcess and a
% calibration run that produced p_opt).

script_dir = fileparts(mfilename('fullpath'));
outdir = fullfile(script_dir, 'output');
addpath(fullfile(script_dir, '../../../Function'));  % pricer.m

% Price surface error
[X,Y] = meshgrid(-delta_put,tau);
% Compute the model volatility surface
V_model = pricer(p_opt,tau_mat,K,theta_mat,S0,Yb_mat,Yt_mat,N,0); % deterministic rates
vol_model = blsimpv(S0,K,Yt_mat,tau_mat,V_model,'Yield',Yb_mat,'Class',opflag_mat);

% Average the middle columns of V_model and vol_model (merge the
% duplicated ATM column, same convention as DataProcess.m)
V_model0 = [V_model(:,1:mid_col_index-1) ...
           (V_model(:,mid_col_index)+V_model(:,mid_col_index+1))/2 ...
            V_model(:,mid_col_index+2:end)];
vol_model0 = [vol_model(:,1:mid_col_index-1) ...
             (vol_model(:,mid_col_index)+vol_model(:,mid_col_index+1))/2 ...
              vol_model(:,mid_col_index+2:end)];

% --- Error computation ---
V_error  = sqrt(((V0 - V_model0) ./ vega0).^2);
vol_error = sqrt((vol_model0 - vol0).^2);

% If vol_error were a vector:
% vol_error = reshape(vol_error, size(X))

figure('Color', 'w');
set(gcf, 'Units', 'inches', 'Position', [0 0 8 6]);
mesh(X, Y, vol_error, ...
    'FaceAlpha', 0.5, ...
    'LineWidth', 1.5);
hold on;
mesh(X, Y, V_error, ...
    'LineStyle', '--', ...
    'FaceAlpha', 0.5, ...
    'LineWidth', 1.5);
grid on;
box on;
view(40, 25);
rotate3d on;
xlabel('\Delta_{BS}', 'FontWeight', 'bold');
ylabel('\tau/y', 'FontWeight', 'bold');
zlabel('f_{loss}(\theta)', 'FontWeight', 'bold');
ylim([min(Y(:)) max(Y(:))]);
zticks(linspace(0, max(zlim), 5));
xticks([0.05, 0.1, 0.15, 0.25, 0.35, 0.5, 0.65, 0.75, 0.85, 0.9, 0.95]);
xticklabels({'-0.05','','-0.15','-0.25','-0.35','ATM','0.35','0.25','0.15','','0.05'});
h_leg = legend('f_{loss}(\sigma(\theta))' , 'f_{loss}(V(\theta))', ...
       'Location', 'northeast', ...
       'Box', 'off', ...
       'Color', 'none');
h_leg.Position = h_leg.Position + [0.03 0.03 0 0];  % nudge up and right
set(gca, 'FontSize', 14);
title('EUR/USD loss functions 01 Dec 2023', ...
      'FontSize', 14, ...
      'FontWeight', 'bold');
if ~exist(outdir, 'dir')
    mkdir(outdir);
end
exportgraphics(gcf, fullfile(outdir, 'EURUSD_price_vs_vol_error_surfacePaper.png'), 'Resolution', 300);
savefig(fullfile(outdir, 'EURUSD_price_vs_vol_error_surfacePaper.fig'));
hold off;


% --- Error computation ---
V_error  = sqrt(((V0 - V_model0) ./ vega0).^2);
vol_error = sqrt((vol_model0 - vol0).^2);

% Vectorisation
Xv = X(:);
Yv = Y(:);
Verr = V_error(:);
Volerr = vol_error(:);

figure('Color', 'w');
set(gcf, 'Units', 'inches', 'Position', [0 0 8 6]);
hold on;

% ==========================================
% Vertical stem lines (excluded from the legend)
% ==========================================
for i = 1:length(Xv)
    plot3([Xv(i) Xv(i)], ...
          [Yv(i) Yv(i)], ...
          [0 Verr(i)], ...
          'k--', ...
          'LineWidth', 0.3, ...
          'HandleVisibility','off');

    plot3([Xv(i) Xv(i)], ...
          [Yv(i) Yv(i)], ...
          [0 Volerr(i)], ...
          'k--', ...
          'LineWidth', 0.3, ...
          'HandleVisibility','off');
end

% ==========================================
% Scatter (keep the handles for the legend)
% ==========================================

hVol = scatter3(Xv, Yv, Volerr, ...
    40, ...
    'r', ...
    'filled');

hPrice = scatter3(Xv, Yv, Verr, ...
    40, ...
    'MarkerEdgeColor', 'g', ...
    'MarkerFaceColor', 'none', ...
    'LineWidth', 1.2);

% ==========================================
% Formatting
% ==========================================

grid on;
box on;
view(40, 25);
rotate3d on;

xlabel('\Delta_{BS}', 'FontWeight', 'bold');
ylabel('\tau/y', 'FontWeight', 'bold');
zlabel('f_{loss}(\theta)', 'FontWeight', 'bold');
ylim([min(Y(:)) max(Y(:))]);
xticks([0.05, 0.1, 0.15, 0.25, 0.35, 0.5, 0.65, 0.75, 0.85, 0.9, 0.95]);
xticklabels({'-0.05','','-0.15','-0.25','-0.35','ATM','0.35','0.25','0.15','','0.05'});

% Legend using the LaTeX interpreter (kept as a commented-out alternative
% to the plain-text version actually used below)
% legend([hVol, hPrice], ...
%        {'$f_{loss}(\sigma(\theta))$', ...
%         '$f_{loss}(V(\theta))$'}, ...
%        'Interpreter','latex', ...
%        'Location', 'northeast', ...
%        'Box', 'off', ...
%        'Color', 'none');
legend(  {'f_{loss}(\sigma(\theta))', ...
        'f_{loss}(V(\theta))'},  ...
       'Location', 'northeast', ...
       'Box', 'off', ...
       'Color', 'none');


set(gca, 'FontSize', 12);

title('EUR/USD loss functions 01 Dec 2023', ...
      'FontSize', 14, ...
      'FontWeight', 'bold');

if ~exist(outdir, 'dir')
    mkdir(outdir);
end

exportgraphics(gcf, fullfile(outdir, 'EURUSD_price_vs_vol_error_stem3D_custom.png'), 'Resolution', 300);

savefig(fullfile(outdir, 'EURUSD_price_vs_vol_error_stem3D_custom.fig'));

hold off;


V_dif = (V_error - vol_error);

figure('Color', 'w');
set(gcf, 'Units', 'inches', 'Position', [0 0 8 6]);
mesh(X, Y, V_dif, ...
    'FaceAlpha', 0.5, ...
    'LineWidth', 1.5);
grid on;
box on;
view(40, 25);
rotate3d on;
xlabel('\Delta_{BS}', 'FontWeight', 'bold');
ylabel('\tau/y', 'FontWeight', 'bold');
zlabel('f_{loss}(\theta)', 'FontWeight', 'bold');
ylim([min(Y(:)) max(Y(:))]);
xticks([0.05, 0.1, 0.15, 0.25, 0.35, 0.5, 0.65, 0.75, 0.85, 0.9, 0.95]);
xticklabels({'-0.05','','-0.15','-0.25','-0.35','ATM','0.35','0.25','0.15','','0.05'});
legend('f_{loss}(\sigma(\theta))' , ...
       'Location', 'northeast', ...
       'Box', 'off', ...
       'Color', 'none');
set(gca, 'FontSize', 14);
title('EUR/USD loss functions 01 Dec 2023', ...
      'FontSize', 14, ...
      'FontWeight', 'bold');
if ~exist(outdir, 'dir')
    mkdir(outdir);
end
exportgraphics(gcf, fullfile(outdir, 'EURUSD_price_vs_vol_error_surface.png'), 'Resolution', 300);
savefig(fullfile(outdir, 'EURUSD_price_vs_vol_error_surface.fig'));
hold off;
