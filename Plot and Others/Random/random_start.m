% Variant of random_start.m: instead of REJECTING Sobol points that
% violate the moment condition of the Fourier pricer (momentConstraint.m),
% this script keeps all n_samples points, tags each one with a
% moment_violation flag (0/1), and shows the effect of the moment filter
% explicitly: one pair of main scatter plots (loss_price vs loss_vol)
% BEFORE and AFTER removing the moment-violating points, a small summary
% table of how many points survive each filter, and the two
% distance-vs-loss plots computed on the final (loss- and moment-
% filtered) point set only.
%
% Requires tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, V, vega, vol0,
% tau_mat0, K0, Yb_mat0, Yt_mat0, opflag_mat, mid_col_index already in
% the workspace (i.e. run after LoadMarketData/DataProcess).
%
% pricer and momentConstraint live in Function/, two levels up
% from here -- add it to the path regardless of MATLAB's current folder
% (same pattern as recompute_theta0_loss.m).
script_dir = fileparts(mfilename('fullpath'));
addpath(fullfile(script_dir, '..', '..', 'Function'));

if ~exist('output2', 'dir')
    mkdir('output2');
end

n_samples = 2000;
N = 1;
numParams = 5*N;

%% Parameter search boundaries (identical to random_start.m)
p_min = zeros(numParams,1);
p_max = zeros(numParams,1);

% kappa
p_min(1:N) = 0;
p_max(1:N) = 5;

% vbar
p_min(N+1:2*N) = 0;
p_max(N+1:2*N) = max(vol(:).^2);

% sigma
p_min(2*N+1:3*N) = 0.005;
p_max(2*N+1:3*N) = 1;

% rho -- same region for every N, matching Calibrator.m's actual
% calibration bounds and the paper's Andersen-condition section ("for
% currencies and commodities [rho] can be negative or positive, so we
% set the search region to rho in [-1,1]").
p_min(3*N+1:4*N) = -1;
p_max(3*N+1:4*N) = 1;

% v0
p_min(4*N+1:5*N) = 0;
p_max(4*N+1:5*N) = max(vol(:).^2);

p_min = p_min(:);
p_max = p_max(:);

tic

if N== 1
rng(42);  % fixes the Owen scrambling below, for reproducible random samples
end
if N==2
rng(84);  % fixes the Owen scrambling below, for reproducible random samples
end
qs = sobolset(numParams, 'Skip', 1000, 'Leap', 100);

% Scrambling
qs = scramble(qs, 'MatousekAffineOwen');

% No rejection step here: draw exactly n_samples points and keep all of them.
sobolUnit = net(qs, n_samples);   % in [0,1]

% Scale into the parameter bounds
parameters = p_min' + (p_max' - p_min') .* sobolUnit;

% Moment-condition flag for every point (1 = violates, see momentConstraint.m):
% the moments E[S^alpha_call] and E[S^alpha_put] must be finite up to the
% longest maturity. Unlike random_start.m, violating points are NOT
% removed here -- they are evaluated and plotted like every other point,
% just tagged, so the effect of filtering them out can be shown explicitly.
moment_violation = false(n_samples,1);
tmax = max(tau_mat(:));
for i = 1:n_samples
    moment_violation(i) = any(momentConstraint(parameters(i,:)', N, tmax) > 0);
end

n_constrprice = 7; % Dupire commented out (was 9)
n_constrvol = 5; % Dupire and tails commented out (was 7)
dataset = zeros(n_samples, numParams + 2 + n_constrprice + 2 + n_constrvol + 1);

parfor i = 1:n_samples
    p_opt = parameters(i,:);
    [c1, f1, details_p_struct] = nonlcon_prices_check(p_opt,tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, N,vega, V);
    details_price = struct2array(details_p_struct);
    [c2, f2, details_v_struct] = nonlcon_vols_check(p_opt, tau_mat, tau_mat0, K, K0, theta_mat, S0, Yb_mat, Yb_mat0, Yt_mat, Yt_mat0, ...
    N,  opflag_mat, mid_col_index, vol0);
    details_vol_fields = struct2array(details_v_struct);
    dataset(i,:) = [p_opt, sum(c1 > 0), f1, details_price, sum(c2 > 0), f2, details_vol_fields, moment_violation(i)];
end
CPUtime_gen = toc;
fprintf('CPUtime: %.8f\n', CPUtime_gen);

if N==1

    base_params = {'K_1', ...           % kappa1, kappa2
             'vbar1',  ...       % vbar1, vbar2
             'sigma1',  ...     % sigma1, sigma2
             'rho1',  ...         % rho1, rho2
             'v0_1'};       % final column: 0/1 arbitrage flag

end

if N==2
base_params = {'K_1', 'K_2', ...           % kappa1, kappa2
             'vbar1', 'vbar2', ...       % vbar1, vbar2
             'sigma1', 'sigma2', ...     % sigma1, sigma2
             'rho1', 'rho2', ...         % rho1, rho2
             'v0_1', 'v0_2'};
end
detail_p_names = {'v_neg_p', 'cal_call_p', 'cal_put_p', 'slope_call_p', 'slope_put_p', ...
                  'butt_call_p', 'butt_put_p'}; % dup_call_p, dup_put_p removed (Dupire commented out)

detail_v_names = {'v_price_v', 'v_pos_v', 'v_calendar_v', 'v_vertical_v', ...
                  'v_durr_v'}; % v_dupire_v, v_tail_v removed (Dupire and tails commented out)

col_names = [base_params, {'arb_price_tot', 'loss_price'}, detail_p_names, ...
             {'arb_vol_tot', 'loss_vol'}, detail_v_names, {'moment_violation'}];

dataset_table = array2table(dataset, 'VariableNames', col_names);


if  N == 1
    model_name = 'Heston';
    %% 1. Data processing & limits
    x_raw = dataset_table.loss_price;
    y_raw = dataset_table.loss_vol;
    z_raw = dataset_table.arb_price_tot + dataset_table.arb_vol_tot;
    mv_raw = logical(dataset_table.moment_violation);
    threshold = 0.05;

    % Filter A: loss threshold only, exactly as random_start.m -- but now
    % computed over a sample that still contains moment-violating points.
    maskA = (x_raw < threshold) & (y_raw < threshold) & isfinite(x_raw) & isfinite(y_raw);
    % Filter B: loss threshold AND moment condition (the "filtered" set
    % used for the rest of the script).
    maskB = maskA & ~mv_raw;

    %% Filter summary table -- printed to the console AND saved to a .txt
    % file, so the exact point counts at each filter stage are kept on
    % disk, not just shown once when the script runs.
    pct_violate_among_lossfiltered = 100*sum(mv_raw(maskA))/sum(maskA);
    summary_file = 'output2/random_search_heston_filter_summary.txt';
    fid_summary = fopen(summary_file, 'w');
    for fid = [1, fid_summary]
        fprintf(fid, '\n--- Filter summary (%s) ---\n', model_name);
        fprintf(fid, '%-38s %7s %10s\n', 'Stage', 'Count', '% of 2000');
        fprintf(fid, '%-38s %7d %9.2f%%\n', 'Total Sobol points', n_samples, 100);
        fprintf(fid, '%-38s %7d %9.2f%%\n', 'Violating moment condition', sum(mv_raw), 100*sum(mv_raw)/n_samples);
        fprintf(fid, '%-38s %7d %9.2f%%\n', 'Loss < threshold (both panels)', sum(maskA), 100*sum(maskA)/n_samples);
        fprintf(fid, '%-38s %7d %9.2f%%\n', 'Loss < threshold AND moment OK', sum(maskB), 100*sum(maskB)/n_samples);
        fprintf(fid, 'Points removed by the moment filter: %d\n', sum(maskA)-sum(maskB));
        fprintf(fid, 'Of the %d loss-filtered points, %.2f%% violate the moment condition.\n', ...
            sum(maskA), pct_violate_among_lossfiltered);
    end
    fclose(fid_summary);

    %% 2. Initial guess (unaffected by the moment filter)
    guess_tmp = load(fullfile('..','..','Res_4_11','H_V_NC.mat'), 'p0');
    p_guess   = guess_tmp.p0(:)';
    [c1g, f1g, ~] = nonlcon_prices_check(p_guess, tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, N, vega, V);
    [c2g, f2g, ~] = nonlcon_vols_check(p_guess, tau_mat, tau_mat0, K, K0, theta_mat, S0, ...
        Yb_mat, Yb_mat0, Yt_mat, Yt_mat0, N, opflag_mat, mid_col_index, vol0);
    x_guess = f1g;
    y_guess = f2g;

    %% 3. Optimised points
    optprice_tmp = load(fullfile('..','..','Res_4_11','H_V_NC.mat'), 'p_opt');
    p_opt_price  = optprice_tmp.p_opt(:)';
    optvol_tmp   = load(fullfile('..','..','Res_4_11','H_vol_NC.mat'), 'p_opt');
    p_opt_vol    = optvol_tmp.p_opt(:)';
    [~, f_opt_price_atprice, ~] = nonlcon_prices_check(p_opt_price, tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, N, vega, V);
    [~, f_opt_vol_atprice, ~]   = nonlcon_vols_check(p_opt_price, tau_mat, tau_mat0, K, K0, theta_mat, S0, ...
        Yb_mat, Yb_mat0, Yt_mat, Yt_mat0, N, opflag_mat, mid_col_index, vol0);
    [~, f_opt_price_atvol, ~]   = nonlcon_prices_check(p_opt_vol, tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, N, vega, V);
    [~, f_opt_vol_atvol, ~]     = nonlcon_vols_check(p_opt_vol, tau_mat, tau_mat0, K, K0, theta_mat, S0, ...
        Yb_mat, Yb_mat0, Yt_mat, Yt_mat0, N, opflag_mat, mid_col_index, vol0);

    %% 4a. Main figure BEFORE the moment filter (filter A: loss threshold only)
    xA = x_raw(maskA); yA = y_raw(maskA); zA = z_raw(maskA);
    hasArbA = zA > 0;
    scoreA = (xA+yA)/2;
    [~, idxA] = min(scoreA);
    x_bestA = xA(idxA); y_bestA = yA(idxA);
    datasetA = dataset_table(maskA,:);
    params_bestA = datasetA{idxA,1:5};

    min_x = 0; max_x = max(xA);
    min_y = 0; max_y = max(yA);
    dx = (max_x - min_x) * 0.05;
    dy = (max_y - min_y) * 0.05;

    figure('Color', 'w'); hold on;
    scatter(xA(~hasArbA), yA(~hasArbA), 80, [0 0.6 0], 'o', 'LineWidth', 1, 'DisplayName', 'No-arbitrage');
    if any(hasArbA)
        scatter(xA(hasArbA), yA(hasArbA), 80, zA(hasArbA), 's', ...
            'MarkerFaceColor', 'none', 'MarkerEdgeColor', 'flat', 'LineWidth', 1, 'HandleVisibility','off');
        colormap(flipud(autumn(256)));
        cb = colorbar;
        cb.Label.String = 'No-arbitrage violations';
        cb.Label.FontWeight = 'bold';
        cb.Label.FontSize = 12;
        clim([0, prctile(zA(hasArbA), 98)+1e-7]);
        cb.Ticks = unique(round(cb.Ticks));
        scatter(NaN, NaN, 80, 's', 'MarkerFaceColor','none', 'MarkerEdgeColor','r', 'LineWidth',1, 'DisplayName','Arbitrage');
    else
        colormap(repmat([0 0.6 0], 256, 1));
        cb = colorbar;
        cb.Label.String = 'No-arbitrage violations';
        cb.Label.FontWeight = 'bold';
        cb.Label.FontSize = 12;
        clim([0 1]);
        cb.Ticks = 0;
    end
    scatter(x_bestA, y_bestA, 80, 'o', 'MarkerFaceColor','k', 'MarkerEdgeColor','k', ...
        'LineWidth',1.5,'DisplayName','Best random guess');
    scatter(x_guess, y_guess, 220, 'p', 'MarkerFaceColor', 'none', 'MarkerEdgeColor', 'k', 'LineWidth', 2, 'DisplayName','Educated guess');
    scatter(f_opt_price_atprice, f_opt_vol_atprice, 220, 'h', 'MarkerFaceColor', 'b', 'MarkerEdgeColor','b', 'LineWidth', 2, 'DisplayName','Optimised, V(\theta_{opt})/\nu');
    scatter(f_opt_price_atvol, f_opt_vol_atvol, 220, 'h', 'MarkerFaceColor', 'none', 'MarkerEdgeColor','r', 'LineWidth', 2, 'DisplayName','Optimised, \sigma(\theta_{opt})');
    grid on; box on;
    xlabel('f_{loss}(V(\theta)/\nu)','FontWeight','bold');
    ylabel('f_{loss}(\sigma(\theta))','FontWeight','bold');
    set(gca, 'FontSize', 12);
    title('Heston','FontSize',14,'FontWeight','bold');
    xlim([min_x-dx, max_x+dx]);
    ylim([min_y-dy, max_y+dy]);
    xticks(0:0.01:0.05);
    yticks(0:0.01:0.05);
    legend('Location','northwest');
    print('-dpng', '-r300', 'output2/random_search_heston_price_vol_all.png');
    savefig('output2/random_search_heston_price_vol_all.fig');

    %% 4b. Main figure AFTER the moment filter (filter B: loss threshold AND moment OK)
    xB = x_raw(maskB); yB = y_raw(maskB); zB = z_raw(maskB);
    hasArbB = zB > 0;
    scoreB = (xB+yB)/2;
    [~, idxB] = min(scoreB);
    x_best = xB(idxB); y_best = yB(idxB);
    datasetB = dataset_table(maskB,:);
    params_best = datasetB{idxB,1:5};
    p_best = params_best;

    fprintf('\nBest dataset parameters (moment-filtered):\n');
    fprintf(['p_best = [\n',...
    ' %f   ... %% kappa\n',...
    ' %f   ... %% vbar\n',...
    ' %f   ... %% sigma\n',...
    ' %f   ... %% rho\n',...
    ' %f ]; %% v0\n'], ...
    params_best(1), params_best(2), params_best(3), params_best(4), params_best(5));
    fprintf('Price RMSE = %.6f\n', x_best);
    fprintf('Vol   RMSE = %.6f\n', y_best);

    min_x = 0; max_x = max(xB);
    min_y = 0; max_y = max(yB);
    dx = (max_x - min_x) * 0.05;
    dy = (max_y - min_y) * 0.05;

    figure('Color', 'w'); hold on;
    scatter(xB(~hasArbB), yB(~hasArbB), 80, [0 0.6 0], 'o', 'LineWidth', 1, 'DisplayName', 'No-arbitrage');
    if any(hasArbB)
        scatter(xB(hasArbB), yB(hasArbB), 80, zB(hasArbB), 's', ...
            'MarkerFaceColor', 'none', 'MarkerEdgeColor', 'flat', 'LineWidth', 1, 'HandleVisibility','off');
        colormap(flipud(autumn(256)));
        cb = colorbar;
        cb.Label.String = 'No-arbitrage violations';
        cb.Label.FontWeight = 'bold';
        cb.Label.FontSize = 12;
        clim([0, prctile(zB(hasArbB), 98)+1e-7]);
        cb.Ticks = unique(round(cb.Ticks));
        scatter(NaN, NaN, 80, 's', 'MarkerFaceColor','none', 'MarkerEdgeColor','r', 'LineWidth',1, 'DisplayName','Arbitrage');
    else
        colormap(repmat([0 0.6 0], 256, 1));
        cb = colorbar;
        cb.Label.String = 'No-arbitrage violations';
        cb.Label.FontWeight = 'bold';
        cb.Label.FontSize = 12;
        clim([0 1]);
        cb.Ticks = 0;
    end
    scatter(x_best, y_best, 80, 'o', 'MarkerFaceColor','k', 'MarkerEdgeColor','k', ...
        'LineWidth',1.5,'DisplayName','Best random guess');
    scatter(x_guess, y_guess, 220, 'p', 'MarkerFaceColor', 'none', 'MarkerEdgeColor', 'k', 'LineWidth', 2, 'DisplayName','Educated guess');
    scatter(f_opt_price_atprice, f_opt_vol_atprice, 220, 'h', 'MarkerFaceColor', 'b', 'MarkerEdgeColor','b', 'LineWidth', 2, 'DisplayName','Optimised, V(\theta_{opt})/\nu');
    scatter(f_opt_price_atvol, f_opt_vol_atvol, 220, 'h', 'MarkerFaceColor', 'none', 'MarkerEdgeColor','r', 'LineWidth', 2, 'DisplayName','Optimised, \sigma(\theta_{opt})');
    grid on; box on;
    xlabel('f_{loss}(V(\theta)/\nu)','FontWeight','bold');
    ylabel('f_{loss}(\sigma(\theta))','FontWeight','bold');
    set(gca, 'FontSize', 12);
    title('Heston','FontSize',14,'FontWeight','bold');
    xlim([min_x-dx, max_x+dx]);
    ylim([min_y-dy, max_y+dy]);
    xticks(0:0.01:0.05);
    yticks(0:0.01:0.05);
    legend('Location','northwest');
    print('-dpng', '-r300', 'output2/random_search_heston_price_vol_filtered.png');
    savefig('output2/random_search_heston_price_vol_filtered.fig');

    %% 5. Distance-vs-loss plots, computed on the moment-filtered set only
    theta_names = base_params;
    Theta = datasetB{:, theta_names};

    theta_opt_tmp = load(fullfile('..','..','Res_4_11','H_V_NC.mat'), 'p_opt');
    theta_opt_price = theta_opt_tmp.p_opt(:)';
    dist_theta_price = vecnorm(Theta - theta_opt_price, 2, 2);
    loss_price_f = datasetB.loss_price;
    arb_tot_price = datasetB.arb_price_tot;
    has_arb_price = arb_tot_price > 0;

    dist_best = norm(p_best - theta_opt_price);
    loss_best = x_best;
    dist_guess = norm(p_guess - theta_opt_price);
    loss_guess = x_guess;

    figure('Color','w'); hold on;
    scatter(dist_theta_price(~has_arb_price), loss_price_f(~has_arb_price), 70, [0 0.6 0], 'o', ...
        'LineWidth', 1, 'DisplayName','No-arbitrage');
    if any(has_arb_price)
        scatter(dist_theta_price(has_arb_price), loss_price_f(has_arb_price), 70, arb_tot_price(has_arb_price), 's', ...
            'MarkerFaceColor','none', 'MarkerEdgeColor','flat', 'LineWidth', 1, 'HandleVisibility','off');
        colormap(flipud(autumn));
        cb = colorbar;
        cb.Label.String = 'No-arbitrage violations';
        cb.Label.FontWeight = 'bold';
        cb.Label.FontSize = 12;
        clim([0 prctile(arb_tot_price(has_arb_price),98)+1e-8]);
        cb.Ticks = unique(round(cb.Ticks));
        scatter(NaN, NaN, 70, 's', 'MarkerFaceColor','none', 'MarkerEdgeColor','r', 'LineWidth',1, 'DisplayName','Arbitrage');
    else
        colormap(repmat([0 0.6 0], 256, 1));
        cb = colorbar;
        cb.Label.String = 'No-arbitrage violations';
        cb.Label.FontWeight = 'bold';
        cb.Label.FontSize = 12;
        clim([0 1]);
        cb.Ticks = 0;
    end
    scatter(dist_best, loss_best, 70, 'o', 'MarkerFaceColor','k', 'MarkerEdgeColor','k', ...
        'LineWidth',1.5,'DisplayName','Best random guess');
    scatter(dist_guess, loss_guess, 220, 'p', 'MarkerFaceColor','none', 'MarkerEdgeColor','k', ...
        'LineWidth', 2, 'DisplayName','Educated guess');
    xline(dist_guess, '--k', 'LineWidth', 1, 'HandleVisibility','off');
    scatter(0, f_opt_price_atprice, 220, 'h', 'MarkerFaceColor','b', 'MarkerEdgeColor','b', ...
        'LineWidth', 2, 'DisplayName','Optimised, V(\theta_{opt})/\nu');
    x_vals = [dist_theta_price; dist_guess; 0];
    y_vals = [loss_price_f; loss_guess; f_opt_price_atprice];
    x_pad = 0.05 * (max(x_vals) - min(x_vals));
    y_pad = 0.05 * (max(y_vals) - min(y_vals));
    xlim([min(x_vals)-x_pad, max(x_vals)+x_pad]);
    ylim([min(y_vals)-y_pad, max(y_vals)+y_pad]);
    xticks(round(linspace(0, max(xlim), 5), 3));
    yticks(0:0.01:0.05);
    grid on; box on;
    xlabel('||\theta - \theta_{opt} ||_2', 'FontWeight','bold');
    ylabel('f_{loss}(V(\theta)/\nu)','FontWeight','bold');
    set(gca, 'FontSize', 12);
    title('Heston','FontSize', 14, 'FontWeight', 'bold');
    legend('Location','northeast');
    print('-dpng', '-r300', 'output2/random_search_heston_price_dist_filtered.png');
    savefig('output2/random_search_heston_price_dist_filtered.fig');

    theta_opt_tmp = load(fullfile('..','..','Res_4_11','H_vol_NC.mat'), 'p_opt');
    theta_opt_vol = theta_opt_tmp.p_opt(:)';
    dist_theta_vol = vecnorm(Theta - theta_opt_vol, 2, 2);
    loss_vol_f = datasetB.loss_vol;
    arb_tot_vol = datasetB.arb_vol_tot;
    has_arb_vol = arb_tot_vol > 0;

    dist_best_v = norm(p_best - theta_opt_vol);
    loss_best_v = y_best;
    dist_guess_v = norm(p_guess - theta_opt_vol);
    loss_guess_v = y_guess;

    figure('Color','w'); hold on;
    scatter(dist_theta_vol(~has_arb_vol), loss_vol_f(~has_arb_vol), 70, [0 0.6 0], 'o', ...
        'LineWidth', 1, 'DisplayName','No-arbitrage');
    if any(has_arb_vol)
        scatter(dist_theta_vol(has_arb_vol), loss_vol_f(has_arb_vol), 70, arb_tot_vol(has_arb_vol), 's', ...
            'MarkerFaceColor','none', 'MarkerEdgeColor','flat', 'LineWidth', 1, 'HandleVisibility','off');
        colormap(flipud(autumn));
        cb = colorbar;
        cb.Label.String = 'No-arbitrage violations';
        cb.Label.FontWeight = 'bold';
        cb.Label.FontSize = 12;
        clim([0 prctile(arb_tot_vol(has_arb_vol),98)+1e-8]);
        cb.Ticks = unique(round(cb.Ticks));
        scatter(NaN, NaN, 70, 's', 'MarkerFaceColor','none', 'MarkerEdgeColor','r', 'LineWidth',1, 'DisplayName','Arbitrage');
    else
        colormap(repmat([0 0.6 0], 256, 1));
        cb = colorbar;
        cb.Label.String = 'No-arbitrage violations';
        cb.Label.FontWeight = 'bold';
        cb.Label.FontSize = 12;
        clim([0 1]);
        cb.Ticks = 0;
    end
    scatter(dist_best_v, loss_best_v, 70, 'o', 'MarkerFaceColor','k', 'MarkerEdgeColor','k', ...
        'LineWidth',1.5,'DisplayName','Best random guess');
    scatter(dist_guess_v, loss_guess_v, 220, 'p', 'MarkerFaceColor','none', 'MarkerEdgeColor','k', ...
        'LineWidth', 2, 'DisplayName','Educated guess');
    xline(dist_guess_v, '--k', 'LineWidth', 1, 'HandleVisibility','off');
    scatter(0, f_opt_vol_atvol, 220, 'h', 'MarkerFaceColor','none', 'MarkerEdgeColor','r', ...
        'LineWidth', 2, 'DisplayName','Optimised, \sigma(\theta_{opt})');
    x_vals = [dist_theta_vol; dist_guess_v; 0];
    y_vals = [loss_vol_f; loss_guess_v; f_opt_vol_atvol];
    x_pad = 0.05 * (max(x_vals) - min(x_vals));
    y_pad = 0.05 * (max(y_vals) - min(y_vals));
    xlim([min(x_vals)-x_pad, max(x_vals)+x_pad]);
    ylim([min(y_vals)-y_pad, max(y_vals)+y_pad]);
    xticks(round(linspace(0, max(xlim), 5), 3));
    yticks(0:0.01:0.05);
    grid on; box on;
    xlabel('||\theta - \theta_{opt} ||_2', 'FontWeight','bold');
    ylabel('f_{loss}(\sigma(\theta))','FontWeight','bold');
    set(gca, 'FontSize', 12);
    title('Heston','FontSize', 14, 'FontWeight', 'bold');
    legend('Location','northeast');
    print('-dpng', '-r300', 'output2/random_search_heston_vol_dist_filtered.png');
    savefig('output2/random_search_heston_vol_dist_filtered.fig');

    % Full workspace (p_best, p_guess, p_opt_*, theta_opt_*, dataset_table,
    % etc.), so other scripts (e.g. contourplot_test.m) can load p_best
    % from here instead of a missing random_Heston.mat.
    save('output2/random_search_heston.mat');
end


if N == 2
    model_name = 'double Heston';
    %% 1. Data processing & limits
    x_raw = dataset_table.loss_price;
    y_raw = dataset_table.loss_vol;
    z_raw = dataset_table.arb_price_tot + dataset_table.arb_vol_tot;
    mv_raw = logical(dataset_table.moment_violation);
    threshold = 0.05;

    maskA = (x_raw < threshold) & (y_raw < threshold) & isfinite(x_raw) & isfinite(y_raw);
    maskB = maskA & ~mv_raw;

    %% Filter summary table -- printed to the console AND saved to a .txt
    % file, so the exact point counts at each filter stage are kept on
    % disk, not just shown once when the script runs.
    pct_violate_among_lossfiltered = 100*sum(mv_raw(maskA))/sum(maskA);
    summary_file = 'output2/random_search_double_heston_filter_summary.txt';
    fid_summary = fopen(summary_file, 'w');
    for fid = [1, fid_summary]
        fprintf(fid, '\n--- Filter summary (%s) ---\n', model_name);
        fprintf(fid, '%-38s %7s %10s\n', 'Stage', 'Count', '% of 2000');
        fprintf(fid, '%-38s %7d %9.2f%%\n', 'Total Sobol points', n_samples, 100);
        fprintf(fid, '%-38s %7d %9.2f%%\n', 'Violating moment condition', sum(mv_raw), 100*sum(mv_raw)/n_samples);
        fprintf(fid, '%-38s %7d %9.2f%%\n', 'Loss < threshold (both panels)', sum(maskA), 100*sum(maskA)/n_samples);
        fprintf(fid, '%-38s %7d %9.2f%%\n', 'Loss < threshold AND moment OK', sum(maskB), 100*sum(maskB)/n_samples);
        fprintf(fid, 'Points removed by the moment filter: %d\n', sum(maskA)-sum(maskB));
        fprintf(fid, 'Of the %d loss-filtered points, %.2f%% violate the moment condition.\n', ...
            sum(maskA), pct_violate_among_lossfiltered);
    end
    fclose(fid_summary);

    %% 2. Initial guess (unaffected by the moment filter)
    guess_tmp = load(fullfile('..','..','Res_4_11','DH_V_NC.mat'), 'p0');
    p_guess   = guess_tmp.p0(:)';
    [c1g, f1g, ~] = nonlcon_prices_check(p_guess, tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, N, vega, V);
    [c2g, f2g, ~] = nonlcon_vols_check(p_guess, tau_mat, tau_mat0, K, K0, theta_mat, S0, ...
        Yb_mat, Yb_mat0, Yt_mat, Yt_mat0, N, opflag_mat, mid_col_index, vol0);
    x_guess = f1g;
    y_guess = f2g;

    %% 3. Optimised points
    optprice_tmp = load(fullfile('..','..','Res_4_11','DH_V_NC.mat'), 'p_opt');
    p_opt_price  = optprice_tmp.p_opt(:)';
    optvol_tmp   = load(fullfile('..','..','Res_4_11','DH_vol_NC.mat'), 'p_opt');
    p_opt_vol    = optvol_tmp.p_opt(:)';
    [~, f_opt_price_atprice, ~] = nonlcon_prices_check(p_opt_price, tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, N, vega, V);
    [~, f_opt_vol_atprice, ~]   = nonlcon_vols_check(p_opt_price, tau_mat, tau_mat0, K, K0, theta_mat, S0, ...
        Yb_mat, Yb_mat0, Yt_mat, Yt_mat0, N, opflag_mat, mid_col_index, vol0);
    [~, f_opt_price_atvol, ~]   = nonlcon_prices_check(p_opt_vol, tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, N, vega, V);
    [~, f_opt_vol_atvol, ~]     = nonlcon_vols_check(p_opt_vol, tau_mat, tau_mat0, K, K0, theta_mat, S0, ...
        Yb_mat, Yb_mat0, Yt_mat, Yt_mat0, N, opflag_mat, mid_col_index, vol0);

    %% 4a. Main figure BEFORE the moment filter (filter A: loss threshold only)
    xA = x_raw(maskA); yA = y_raw(maskA); zA = z_raw(maskA);
    hasArbA = zA > 0;
    scoreA = (xA+yA)/2;
    [~, idxA] = min(scoreA);
    x_bestA = xA(idxA); y_bestA = yA(idxA);
    datasetA = dataset_table(maskA,:);
    params_bestA = datasetA{idxA,1:10};

    min_x = 0; max_x = max(xA);
    min_y = 0; max_y = max(yA);
    dx = (max_x - min_x) * 0.05;
    dy = (max_y - min_y) * 0.05;

    figure('Color', 'w'); hold on;
    scatter(xA(~hasArbA), yA(~hasArbA), 80, [0 0.6 0], 'o', 'LineWidth', 1, 'DisplayName', 'No-arbitrage');
    if any(hasArbA)
        scatter(xA(hasArbA), yA(hasArbA), 80, zA(hasArbA), 's', ...
            'MarkerFaceColor', 'none', 'MarkerEdgeColor', 'flat', 'LineWidth', 1, 'HandleVisibility','off');
        colormap(flipud(autumn(256)));
        cb = colorbar;
        cb.Label.String = 'No-arbitrage violations';
        cb.Label.FontWeight = 'bold';
        cb.Label.FontSize = 12;
        clim([0, prctile(zA(hasArbA), 98)+1e-7]);
        cb.Ticks = unique(round(cb.Ticks));
        scatter(NaN, NaN, 80, 's', 'MarkerFaceColor','none', 'MarkerEdgeColor','r', 'LineWidth',1, 'DisplayName','Arbitrage');
    else
        colormap(repmat([0 0.6 0], 256, 1));
        cb = colorbar;
        cb.Label.String = 'No-arbitrage violations';
        cb.Label.FontWeight = 'bold';
        cb.Label.FontSize = 12;
        clim([0 1]);
        cb.Ticks = 0;
    end
    scatter(x_bestA, y_bestA, 80, 'o', 'MarkerFaceColor','k', 'MarkerEdgeColor','k', ...
        'LineWidth',1.5,'DisplayName','Best random guess');
    scatter(x_guess, y_guess, 220, 'p', 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'LineWidth', 2, 'DisplayName','Educated guess');
    scatter(f_opt_price_atprice, f_opt_vol_atprice, 220, 'H', 'MarkerFaceColor', 'b', 'MarkerEdgeColor','b', 'LineWidth', 2, 'DisplayName','Optimised, V(\theta_{opt})/\nu');
    scatter(f_opt_price_atvol, f_opt_vol_atvol, 220, 'H', 'MarkerFaceColor', 'none', 'MarkerEdgeColor','r', 'LineWidth', 2, 'DisplayName','Optimised, \sigma(\theta_{opt})');
    grid on; box on;
    xlabel('f_{loss}(V(\theta)/\nu)','FontWeight','bold');
    ylabel('f_{loss}(\sigma(\theta))','FontWeight','bold');
    set(gca, 'FontSize', 12);
    title('Double Heston','FontSize',14,'FontWeight','bold');
    xlim([min_x-dx, max_x+dx]);
    ylim([min_y-dy, max_y+dy]);
    xticks(0:0.01:0.05);
    yticks(0:0.01:0.05);
    legend('Location','northwest');
    print('-dpng', '-r300', 'output2/random_search_double_heston_price_vol_all.png');
    savefig('output2/random_search_double_heston_price_vol_all.fig');

    %% 4b. Main figure AFTER the moment filter (filter B: loss threshold AND moment OK)
    xB = x_raw(maskB); yB = y_raw(maskB); zB = z_raw(maskB);
    hasArbB = zB > 0;
    scoreB = (xB+yB)/2;
    [~, idxB] = min(scoreB);
    x_best = xB(idxB); y_best = yB(idxB);
    datasetB = dataset_table(maskB,:);
    params_best = datasetB{idxB,1:10};
    p_best = params_best;

    fprintf('\nBest dataset parameters (moment-filtered):\n');
    fprintf(['p_best = [\n',...
    ' %f   %f   ... %% kappa\n',...
    ' %f   %f   ... %% vbar\n',...
    ' %f   %f   ... %% sigma\n',...
    ' %f   %f   ... %% rho\n',...
    ' %f   %f ]; %% v0\n'], ...
    params_best(1), params_best(2), params_best(3), params_best(4), ...
    params_best(5), params_best(6), params_best(7), params_best(8), ...
    params_best(9), params_best(10));
    fprintf('Price RMSE = %.6f\n', x_best);
    fprintf('Vol   RMSE = %.6f\n', y_best);

    min_x = 0; max_x = max(xB);
    min_y = 0; max_y = max(yB);
    dx = (max_x - min_x) * 0.05;
    dy = (max_y - min_y) * 0.05;

    figure('Color', 'w'); hold on;
    scatter(xB(~hasArbB), yB(~hasArbB), 80, [0 0.6 0], 'o', 'LineWidth', 1, 'DisplayName', 'No-arbitrage');
    if any(hasArbB)
        scatter(xB(hasArbB), yB(hasArbB), 80, zB(hasArbB), 's', ...
            'MarkerFaceColor', 'none', 'MarkerEdgeColor', 'flat', 'LineWidth', 1, 'HandleVisibility','off');
        colormap(flipud(autumn(256)));
        cb = colorbar;
        cb.Label.String = 'No-arbitrage violations';
        cb.Label.FontWeight = 'bold';
        cb.Label.FontSize = 12;
        clim([0, prctile(zB(hasArbB), 98)+1e-7]);
        cb.Ticks = unique(round(cb.Ticks));
        scatter(NaN, NaN, 80, 's', 'MarkerFaceColor','none', 'MarkerEdgeColor','r', 'LineWidth',1, 'DisplayName','Arbitrage');
    else
        colormap(repmat([0 0.6 0], 256, 1));
        cb = colorbar;
        cb.Label.String = 'No-arbitrage violations';
        cb.Label.FontWeight = 'bold';
        cb.Label.FontSize = 12;
        clim([0 1]);
        cb.Ticks = 0;
    end
    scatter(x_best, y_best, 80, 'o', 'MarkerFaceColor','k', 'MarkerEdgeColor','k', ...
        'LineWidth',1.5,'DisplayName','Best random guess');
    scatter(x_guess, y_guess, 220, 'p', 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'LineWidth', 2, 'DisplayName','Educated guess');
    scatter(f_opt_price_atprice, f_opt_vol_atprice, 220, 'H', 'MarkerFaceColor', 'b', 'MarkerEdgeColor','b', 'LineWidth', 2, 'DisplayName','Optimised, V(\theta_{opt})/\nu');
    scatter(f_opt_price_atvol, f_opt_vol_atvol, 220, 'H', 'MarkerFaceColor', 'none', 'MarkerEdgeColor','r', 'LineWidth', 2, 'DisplayName','Optimised, \sigma(\theta_{opt})');
    grid on; box on;
    xlabel('f_{loss}(V(\theta)/\nu)','FontWeight','bold');
    ylabel('f_{loss}(\sigma(\theta))','FontWeight','bold');
    set(gca, 'FontSize', 12);
    title('Double Heston','FontSize',14,'FontWeight','bold');
    xlim([min_x-dx, max_x+dx]);
    ylim([min_y-dy, max_y+dy]);
    xticks(0:0.01:0.05);
    yticks(0:0.01:0.05);
    legend('Location','northwest');
    print('-dpng', '-r300', 'output2/random_search_double_heston_price_vol_filtered.png');
    savefig('output2/random_search_double_heston_price_vol_filtered.fig');

    %% 5. Distance-vs-loss plots, computed on the moment-filtered set only
    theta_names = base_params;
    Theta = datasetB{:, theta_names};

    theta_opt_tmp = load(fullfile('..','..','Res_4_11','DH_V_NC.mat'), 'p_opt');
    theta_opt_price = theta_opt_tmp.p_opt(:)';
    dist_theta_price = vecnorm(Theta - theta_opt_price, 2, 2);
    loss_price_f = datasetB.loss_price;
    arb_tot_price = datasetB.arb_price_tot;
    has_arb_price = arb_tot_price > 0;

    dist_best = norm(p_best - theta_opt_price);
    loss_best = x_best;
    dist_guess = norm(p_guess - theta_opt_price);
    loss_guess = x_guess;

    figure('Color','w'); hold on;
    scatter(dist_theta_price(~has_arb_price), loss_price_f(~has_arb_price), 70, [0 0.6 0], 'o', ...
        'LineWidth', 1, 'DisplayName','No-arbitrage');
    if any(has_arb_price)
        scatter(dist_theta_price(has_arb_price), loss_price_f(has_arb_price), 70, arb_tot_price(has_arb_price), 's', ...
            'MarkerFaceColor','none', 'MarkerEdgeColor','flat', 'LineWidth', 1, 'HandleVisibility','off');
        colormap(flipud(autumn));
        cb = colorbar;
        cb.Label.String = 'No-arbitrage violations';
        cb.Label.FontWeight = 'bold';
        cb.FontSize = 12;
        clim([0 prctile(arb_tot_price(has_arb_price),98)+1e-8]);
        cb.Ticks = unique(round(cb.Ticks));
        scatter(NaN, NaN, 70, 's', 'MarkerFaceColor','none', 'MarkerEdgeColor','r', 'LineWidth',1, 'DisplayName','Arbitrage');
    else
        colormap(repmat([0 0.6 0], 256, 1));
        cb = colorbar;
        cb.Label.String = 'No-arbitrage violations';
        cb.Label.FontWeight = 'bold';
        cb.Label.FontSize = 12;
        clim([0 1]);
        cb.Ticks = 0;
    end
    scatter(dist_best, loss_best, 70, 'o', 'MarkerFaceColor','k', 'MarkerEdgeColor','k', ...
        'LineWidth',1.5,'DisplayName','Best random guess');
    scatter(dist_guess, loss_guess, 220, 'p', 'MarkerFaceColor','w', 'MarkerEdgeColor','k', ...
        'LineWidth', 2, 'DisplayName','Educated guess');
    xline(dist_guess, '--k', 'LineWidth', 1, 'HandleVisibility','off');
    scatter(0, f_opt_price_atprice, 220, 'h', 'MarkerFaceColor','b', 'MarkerEdgeColor','b', ...
        'LineWidth', 2, 'DisplayName','Optimised, V(\theta_{opt})/\nu');
    x_vals = [dist_theta_price; dist_guess; 0];
    y_vals = [loss_price_f; loss_guess; f_opt_price_atprice];
    x_pad = 0.05 * (max(x_vals) - min(x_vals));
    y_pad = 0.05 * (max(y_vals) - min(y_vals));
    xlim([min(x_vals)-x_pad, max(x_vals)+x_pad]);
    ylim([min(y_vals)-y_pad, max(y_vals)+y_pad]);
    xticks(round(linspace(0, max(xlim), 5), 3));
    yticks(0:0.01:0.05);
    grid on; box on;
    xlabel('||\theta - \theta_{opt} ||_2', 'FontWeight','bold');
    ylabel('f_{loss}(V(\theta)/\nu)','FontWeight','bold');
    set(gca, 'FontSize', 12);
    title('Double Heston','FontSize', 14, 'FontWeight', 'bold');
    legend('Location','northeast');
    print('-dpng', '-r300', 'output2/random_search_double_heston_price_dist_filtered.png');
    savefig('output2/random_search_double_heston_price_dist_filtered.fig');

    theta_opt_tmp = load(fullfile('..','..','Res_4_11','DH_vol_NC.mat'), 'p_opt');
    theta_opt_vol = theta_opt_tmp.p_opt(:)';
    dist_theta_vol = vecnorm(Theta - theta_opt_vol, 2, 2);
    loss_vol_f = datasetB.loss_vol;
    arb_tot_vol = datasetB.arb_vol_tot;
    has_arb_vol = arb_tot_vol > 0;

    dist_best_v = norm(p_best - theta_opt_vol);
    loss_best_v = y_best;
    dist_guess_v = norm(p_guess - theta_opt_vol);
    loss_guess_v = y_guess;

    figure('Color','w'); hold on;
    scatter(dist_theta_vol(~has_arb_vol), loss_vol_f(~has_arb_vol), 70, [0 0.6 0], 'o', ...
        'LineWidth', 1, 'DisplayName','No-arbitrage');
    if any(has_arb_vol)
        scatter(dist_theta_vol(has_arb_vol), loss_vol_f(has_arb_vol), 70, arb_tot_vol(has_arb_vol), 's', ...
            'MarkerFaceColor','none', 'MarkerEdgeColor','flat', 'LineWidth', 1, 'HandleVisibility','off');
        colormap(flipud(autumn));
        cb = colorbar;
        cb.Label.String = 'No-arbitrage violations';
        cb.Label.FontWeight = 'bold';
        cb.Label.FontSize = 12;
        clim([0 prctile(arb_tot_vol(has_arb_vol),98)+1e-8]);
        cb.Ticks = unique(round(cb.Ticks));
        scatter(NaN, NaN, 70, 's', 'MarkerFaceColor','none', 'MarkerEdgeColor','r', 'LineWidth',1, 'DisplayName','Arbitrage');
    else
        colormap(repmat([0 0.6 0], 256, 1));
        cb = colorbar;
        cb.Label.String = 'No-arbitrage violations';
        cb.Label.FontWeight = 'bold';
        cb.Label.FontSize = 12;
        clim([0 1]);
        cb.Ticks = 0;
    end
    scatter(dist_best_v, loss_best_v, 70, 'o', 'MarkerFaceColor','k', 'MarkerEdgeColor','k', ...
        'LineWidth',1.5,'DisplayName','Best random guess');
    scatter(dist_guess_v, loss_guess_v, 220, 'p', 'MarkerFaceColor','w', 'MarkerEdgeColor','k', ...
        'LineWidth', 2, 'DisplayName','Educated guess');
    xline(dist_guess_v, '--k', 'LineWidth', 1, 'HandleVisibility','off');
    scatter(0, f_opt_vol_atvol, 220, 'h', 'MarkerFaceColor','none', 'MarkerEdgeColor','r', ...
        'LineWidth', 2, 'DisplayName','Optimised, \sigma(\theta_{opt})');
    x_vals = [dist_theta_vol; dist_guess_v; 0];
    y_vals = [loss_vol_f; loss_guess_v; f_opt_vol_atvol];
    x_pad = 0.05 * (max(x_vals) - min(x_vals));
    y_pad = 0.05 * (max(y_vals) - min(y_vals));
    xlim([min(x_vals)-x_pad, max(x_vals)+x_pad]);
    ylim([min(y_vals)-y_pad, max(y_vals)+y_pad]);
    xticks(round(linspace(0, max(xlim), 5), 3));
    yticks(0:0.01:0.05);
    grid on; box on;
    xlabel('||\theta - \theta_{opt} ||_2', 'FontWeight','bold');
    ylabel('f_{loss}(\sigma(\theta))','FontWeight','bold');
    set(gca, 'FontSize', 12);
    title('Double Heston','FontSize', 14, 'FontWeight', 'bold');
    legend('Location','northeast');
    print('-dpng', '-r300', 'output2/random_search_double_heston_vol_dist_filtered.png');
    savefig('output2/random_search_double_heston_vol_dist_filtered.fig');

    % Full workspace (p_best, p_guess, p_opt_*, theta_opt_*, dataset_table,
    % etc.), so other scripts (e.g. contourplot_test.m) can load p_best
    % from here instead of a missing random_double_Heston.mat.
    save('output2/random_search_double_heston.mat');
end
