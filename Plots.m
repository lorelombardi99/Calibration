if surface_plot==1
    selected_date.Format = 'dd MMM yyyy';
    % Plots
    [X,Y] = meshgrid(-delta_put,tau);
    % Compute the model volatility surface
    V_model = pricer(p_opt,tau_mat,K,theta_mat,S0,Yb_mat,Yt_mat,N);
    vol_model = blsimpv(S0,K,Yt_mat,tau_mat,V_model,'Yield',Yb_mat,'Class',opflag_mat);

    % Average middle columns of V_model and vol_model
    V_model0 = [V_model(:,1:mid_col_index-1) ...
               (V_model(:,mid_col_index)+V_model(:,mid_col_index+1))/2 ...
                V_model(:,mid_col_index+2:end)];
    vol_model0 = [vol_model(:,1:mid_col_index-1) ...
                 (vol_model(:,mid_col_index)+vol_model(:,mid_col_index+1))/2 ...
                  vol_model(:,mid_col_index+2:end)];

    % Plot the fit of the option prices, delta grid
    figure('Color', 'w');
    mesh(X, Y, V0, 'FaceAlpha', 0.5, 'LineWidth', 1.5);
    hold on;
    mesh(X, Y, V_model0, 'LineStyle', '--', 'FaceAlpha', 0.5, 'LineWidth', 1.5);
    grid on; 
    box on;
    view(40, 25);
    rotate3d on;
    xlabel('\Delta_{BS}', 'FontWeight', 'bold');
    ylabel('\tau/y', 'FontWeight', 'bold');
    zlabel('V/$', 'FontWeight', 'bold');
    ylim([min(Y(:)) max(Y(:))]);
    xticks([0.05, 0.1, 0.15, 0.25, 0.35, 0.5, 0.65, 0.75, 0.85, 0.9, 0.95]);
    xticklabels({'-0.05','','-0.15','-0.25','-0.35','ATM','0.35','0.25','0.15','','0.05'});
    legend('Market', 'Optimised', 'Location', 'northeast', 'Box', 'off', 'Color', 'none');
    set(gca, 'FontSize', 12);
    title('EUR/USD option price ' + string(selected_date), 'FontSize', 14, 'FontWeight', 'bold');
    if ~exist('output', 'dir'), mkdir('output'); end
    print('-dpng', '-r300', 'output/EURUSD_price_surface.png');
    savefig('output/EURUSD_price_surface.fig');
    hold off;
    
    figure('Color', 'w');
    hold on;
    [nRows, nCols] = size(K0);
    
    % Colormap settings
    cmap = parula(256);
    V_min = min([V0(:); V_model0(:)]);
    V_max = max([V0(:); V_model0(:)]);
    clim([V_min V_max]);
    
    % MARKET PRICE SURFACE
    for i = 1:nRows
        for j = 1:(nCols-1)
            z = V0(i, j:j+1); x = K0(i, j:j+1); y = tau_mat0(i, j:j+1);
            color_idx = round((mean(z)-V_min)/(V_max-V_min)*255)+1;
            plot3(x, y, z, '-', 'Color', cmap(max(1,min(256,color_idx)),:), 'LineWidth', 1.5);
        end
    end
    for j = 1:nCols
        for i = 1:(nRows-1)
            z = V0(i:i+1, j); x = K0(i:i+1, j); y = tau_mat0(i:i+1, j);
            color_idx = round((mean(z)-V_min)/(V_max-V_min)*255)+1;
            plot3(x, y, z, '-', 'Color', cmap(max(1,min(256,color_idx)),:), 'LineWidth', 1.5);
        end
    end
    
    % MODEL PRICE SURFACE
    for i = 1:nRows
        for j = 1:(nCols-1)
            z = V_model0(i, j:j+1); x = K0(i, j:j+1); y = tau_mat0(i, j:j+1);
            color_idx = round((mean(z)-V_min)/(V_max-V_min)*255)+1;
            plot3(x, y, z, '--', 'Color', cmap(max(1,min(256,color_idx)),:), 'LineWidth', 1.5);
        end
    end
    for j = 1:nCols
        for i = 1:(nRows-1)
            z = V_model0(i:i+1, j); x = K0(i:i+1, j); y = tau_mat0(i:i+1, j);
            color_idx = round((mean(z)-V_min)/(V_max-V_min)*255)+1;
            plot3(x, y, z, '--', 'Color', cmap(max(1,min(256,color_idx)),:), 'LineWidth', 1.5);
        end
    end
    
    % LABELS & STYLE
    grid on; box on;
    xlabel('K/$', 'FontWeight', 'bold');
    ylabel('\tau / y', 'FontWeight', 'bold');
    zlabel('V/$', 'FontWeight', 'bold');
    set(gca, 'FontSize', 12);
    title('EUR/USD option price', 'FontSize', 14, 'FontWeight', 'bold');
    view(40, 25); rotate3d on; colormap(parula);
    
    % LEGEND WITH EMPTY RECTANGLES AND BLUE BORDERS
    blueCol = [0 0.447 0.741];
    h1 = patch(nan, nan, 'w', 'EdgeColor', blueCol, 'LineWidth', 1.5); % Solid
    h2 = patch(nan, nan, 'w', 'EdgeColor', blueCol, 'LineStyle', '--', 'LineWidth', 1.5); % Dashed
    legend([h1 h2], {'Market', 'Optimised'}, 'Location', 'northeast', 'Box', 'off');

    if ~exist('output', 'dir'), mkdir('output'); end
    print('-dpng', '-r300', 'output/EURUSD_price_surface_K_grid.png');
    savefig('output/EURUSD_price_surface_K_grid.fig');
    hold off;

    figure('Color', 'w'); 
    mesh(X, Y, vol0, 'FaceAlpha', 0.5, 'LineWidth', 1.5);
    hold on;
    mesh(X, Y, vol_model0, 'LineStyle', '--', 'FaceAlpha', 0.5, 'LineWidth', 1.5);
    grid on; 
    box on;
    view(40, 25);
    rotate3d on;
    
    xlabel('\Delta_{BS}', 'FontWeight', 'bold');
    ylabel('\tau/y', 'FontWeight', 'bold');
    zlabel('\sigma_{BS}/y^{-1/2}', 'FontWeight', 'bold');
    ylim([min(Y(:)) max(Y(:))]);
    xticks([0.05, 0.1, 0.15, 0.25, 0.35, 0.5, 0.65, 0.75, 0.85, 0.9, 0.95]);
    xticklabels({'-0.05','','-0.15','-0.25','-0.35','ATM','0.35','0.25','0.15','','0.05'});
    legend('Market', 'Optimised', 'Location', 'northeast', 'Box', 'off', 'Color', 'none');
    set(gca, 'FontSize', 12);
    title('Implied volatility', 'FontSize', 14, 'FontWeight', 'bold');
    if ~exist('output', 'dir'), mkdir('output'); end
    print('-dpng', '-r300', 'output/EURUSD_volatility_surface_neg_delta_inverted.png');
    savefig('output/EURUSD_volatility_surface_delta.fig');
    hold off;

    % VOL MARKET vs MODEL
    figure('Color', 'w');
    hold on;
    [nRows, nCols] = size(K0);
    
    % Colormap settings
    cmap = parula(256);
    vol_min = min([vol0(:); vol_model0(:)]);
    vol_max = max([vol0(:); vol_model0(:)]);
    clim([vol_min vol_max]);
    
    % MARKET SURFACE (solid lines)
    for i = 1:nRows
        for j = 1:(nCols-1)
            z = vol0(i, j:j+1); x = K0(i, j:j+1); y = tau_mat0(i, j:j+1);
            color_idx = round((mean(z)-vol_min)/(vol_max-vol_min)*255)+1;
            plot3(x, y, z, '-', 'Color', cmap(max(1,min(256,color_idx)),:), 'LineWidth', 1.5);
        end
    end
    for j = 1:nCols
        for i = 1:(nRows-1)
            z = vol0(i:i+1, j); x = K0(i:i+1, j); y = tau_mat0(i:i+1, j);
            color_idx = round((mean(z)-vol_min)/(vol_max-vol_min)*255)+1;
            plot3(x, y, z, '-', 'Color', cmap(max(1,min(256,color_idx)),:), 'LineWidth', 1.5);
        end
    end
    
    % MODEL SURFACE (dashed lines)
    for i = 1:nRows
        for j = 1:(nCols-1)
            z = vol_model0(i, j:j+1); x = K0(i, j:j+1); y = tau_mat0(i, j:j+1);
            color_idx = round((mean(z)-vol_min)/(vol_max-vol_min)*255)+1;
            plot3(x, y, z, '--', 'Color', cmap(max(1,min(256,color_idx)),:), 'LineWidth', 1.5);
        end
    end
    for j = 1:nCols
        for i = 1:(nRows-1)
            z = vol_model0(i:i+1, j); x = K0(i:i+1, j); y = tau_mat0(i:i+1, j);
            color_idx = round((mean(z)-vol_min)/(vol_max-vol_min)*255)+1;
            plot3(x, y, z, '--', 'Color', cmap(max(1,min(256,color_idx)),:), 'LineWidth', 1.5);
        end
    end
    
    % LABELS & STYLE (unified)
    grid on; box on;
    xlabel('K/$', 'FontWeight', 'bold');
    ylabel('\tau / y', 'FontWeight', 'bold');
    zlabel('\sigma_{BS}/y^{-1/2}', 'FontWeight', 'bold');
    set(gca, 'FontSize', 12);
    title('Implied Volatility ' + string(selected_date), 'FontSize', 14, 'FontWeight', 'bold');
    
    view(40, 25);
    rotate3d on;
    colormap(parula);
    
    % LEGEND WITH EMPTY RECTANGLES AND BLUE BORDERS
    blueCol = [0 0.447 0.741];
    h1 = patch(nan, nan, 'w', 'EdgeColor', blueCol, 'LineWidth', 1.5); 
    h2 = patch(nan, nan, 'w', 'EdgeColor', blueCol, 'LineStyle', '--', 'LineWidth', 1.5);
    legend([h1 h2], {'Market', 'Optimised'}, 'Location', 'northeast', 'Box', 'off');
    if ~exist('output', 'dir'), mkdir('output'); end
    print('-dpng', '-r300', 'output/EURUSD_vol_surface_K_grid.png');
    savefig('output/EURUSD_vol_surface_K_grid.fig');
    hold off;
end

%% Surface Error

if surface_error_plot==1
    % Price surface error
    V_error= sqrt(((V0 - V_model0) ./ vega0).^2);
    figure('Color', 'w');
    mesh(X, Y, V_error, 'FaceAlpha', 0.8)
    hold on
    xlabel('\Delta_{BS}', 'FontWeight', 'bold')
    ylabel('\tau (years)', 'FontWeight', 'bold')
    zlabel('RSE vega weighted', 'FontWeight', 'bold')
    set(gca, 'FontSize', 12);
    title(['EUR/USD Option Price - Vega-weighted Root Squared Error ' string(selected_date)], 'FontSize', 14, 'FontWeight', 'bold')
    view(40, 25)
    rotate3d on
    colormap parula
    %colorbar
    shading interp
    print('-dpng', 'output/EURUSD_option_price_vegaweighted_root_squared_error_surface.png')
    savefig('output/EURUSD_option_price_vegaweighted_root_squared_error_surface.fig')

    % Vega-weighted error - line-based surface
    figure('Color', 'w');
    hold on
    [nRows, nCols] = size(K0);
    % Colormap
    cmap = parula(256);
    E_min = min(V_error(:));
    E_max = max(V_error(:));
    clim([E_min E_max]);
    for i = 1:nRows
        for j = 1:(nCols-1)
            z = V_error(i, j:j+1);
            x = K0(i, j:j+1);
            y = tau_mat0(i, j:j+1);
            color_idx = round( (mean(z)-E_min)/(E_max-E_min)*255 ) + 1;
            plot3(x, y, z, '-', 'Color', cmap(color_idx,:), 'LineWidth', 1);
        end
    end

    for j = 1:nCols
        for i = 1:(nRows-1)
            z = V_error(i:i+1, j);
            x = K0(i:i+1, j);
            y = tau_mat0(i:i+1, j);
            color_idx = round( (mean(z)-E_min)/(E_max-E_min)*255 ) + 1;
            plot3(x, y, z, '-', 'Color', cmap(color_idx,:), 'LineWidth', 1);
        end
    end
    xlabel('Strike K', 'FontWeight', 'bold')
    ylabel('\tau / y', 'FontWeight', 'bold')
    zlabel('Vega-weighted error', 'FontWeight', 'bold')
    set(gca, 'FontSize', 12);
    title(['EUR/USD Option Price – Vega-weighted Root Squared Error ' string(selected_date)], 'FontSize', 14, 'FontWeight', 'bold')
    view(40,25)
    grid on
    colormap(parula)
    print('-dpng', 'output/EURUSD_option_price_vegaweighted_root_squared_error_surface_K_grid.png')
    savefig('output/EURUSD_option_price_vegaweighted_root_squared_error_surface_K_grid.fig')
    hold off

    % Vol surface error
    vol_error = sqrt((vol0 - vol_model0).^2);
    figure('Color', 'w');
    mesh(X, Y, vol_error, 'FaceAlpha', 0.8)
    hold on
    xlabel('\Delta_{BS}', 'FontWeight', 'bold')
    ylabel('\tau/y', 'FontWeight', 'bold')
    zlabel('RSE', 'FontWeight', 'bold')
    set(gca, 'FontSize', 12);
    title('EUR/USD Implied Volatility - Root Square Errors ' + string(selected_date), 'FontSize', 14, 'FontWeight', 'bold')
    view(40, 25)
    rotate3d on
    colormap parula
    %colorbar
    shading interp
    xticks([0.05,0.1,0.15,0.25,0.35,0.5,0.65,0.75,0.85,0.9,0.95])
    xticklabels({-0.05,'',-0.15,-0.25,-0.35,'ATM',0.35,0.25,0.15,'',0.05})
    
    print('-dpng', 'output/EURUSD_volatility_surface_error_surface.png')
    savefig('output/EURUSD_volatility_surface_error_surface.fig')

    % VOLATILITY ERROR SURFACE (line-based, using strikes K0)
    vol_error = sqrt((vol0 - vol_model0).^2);
    figure('Color', 'w');
    hold on
    [nRows, nCols] = size(K0);
    % Colormap
    cmap = parula(256);
    E_min = min(vol_error(:));
    E_max = max(vol_error(:));
    clim([E_min E_max]);

    for i = 1:nRows
        for j = 1:(nCols-1)
            z = vol_error(i, j:j+1);
            x = K0(i, j:j+1);          % STRIKE GRID
            y = tau_mat0(i, j:j+1);    % MATURITY GRID
            color_idx = round((mean(z)-E_min)/(E_max-E_min)*255) + 1;
            plot3(x, y, z, '-', 'Color', cmap(color_idx,:), 'LineWidth', 1.4);
        end
    end

    for j = 1:nCols
        for i = 1:(nRows-1)
            z = vol_error(i:i+1, j);
            x = K0(i:i+1, j);
            y = tau_mat0(i:i+1, j);
            color_idx = round((mean(z)-E_min)/(E_max-E_min)*255) + 1;
            plot3(x, y, z, '-', 'Color', cmap(color_idx,:), 'LineWidth', 1.4);
        end
    end

    % LABELS & STYLE
    xlabel('Strike K', 'FontWeight', 'bold')
    ylabel('\tau / y', 'FontWeight', 'bold')
    zlabel('RSE (sqrt((vol - volModel)^2))', 'FontWeight', 'bold')
    set(gca, 'FontSize', 12);
    title("EUR/USD Implied Volatility Error - RSE " + string(selected_date), 'FontSize', 14, 'FontWeight', 'bold')
    view(40, 25)
    grid on
    colormap(parula)
    hold off

    % Save
    print('-dpng','output/EURUSD_volatility_error_surface_K_mesh.png')
    savefig('output/EURUSD_volatility_error_surface_K_mesh.fig')
end

if smile_plot==1
    [nRows, nCols] = size(K0);
    tau_list = tau_mat0(:,1);

    figure('Color', 'w');
    nColumns = 3;
    nRowsLayout = ceil(nRows / nColumns);
    tiledlayout(nRowsLayout, nColumns, 'TileSpacing', 'compact', 'Padding', 'compact');

    redCol = [0.85 0.33 0.1];
    greenCol = [0.47 0.67 0.19];

    for i = 1:nRows
        nexttile;
        plot(K0(i,:), vol0(i,:), '-o', 'Color', redCol, 'LineWidth', 1.5, 'MarkerSize', 4, 'MarkerFaceColor', 'w');
        hold on;
        plot(K0(i,:), vol_model0(i,:), '--s', 'Color', greenCol, 'LineWidth', 1.5, 'MarkerSize', 4);

        xlabel('Strike K', 'FontWeight', 'bold');
        ylabel('\sigma_{BS}/y^{-1/2}', 'FontWeight', 'bold');
        title(['\tau = ' num2str(tau_list(i), '%.3f') ' y'], 'FontSize', 10, 'FontWeight', 'bold');
        grid on; box on;

        xlim([min(K0(i,:)) max(K0(i,:))]);
        set(gca, 'FontSize', 9);

        if i == 1
            h1 = patch(nan, nan, 'w', 'EdgeColor', redCol, 'LineWidth', 1.5);
            h2 = patch(nan, nan, 'w', 'EdgeColor', greenCol, 'LineStyle', '--', 'LineWidth', 1.5);
            legend([h1 h2], {'Market', 'Optimised'}, 'Location', 'best', 'Box', 'off');
        end
    end

    sgtitle('EUR/USD Implied Volatility Smiles: Market vs Model ' + string(selected_date), 'FontSize', 14, 'FontWeight', 'bold');

    if ~exist('output', 'dir'), mkdir('output'); end
    print('-dpng', '-r300', 'output/EURUSD_smiles_grid_final.png');
    savefig('output/EURUSD_smiles_grid_final.fig');

    [nRows, nCols] = size(vol0); % nRows are the maturities (16)
    tau_list = tau_mat0(:,1);

    figure('Color', 'w');
    nColumns = 3;
    nRowsLayout = ceil(nRows / nColumns);
    tiledlayout(nRowsLayout, nColumns, 'TileSpacing', 'compact', 'Padding', 'compact');

    redCol = [0.85 0.33 0.1];
    greenCol = [0.47 0.67 0.19];

    for i = 1:nRows
        nexttile;
        % If delta_put is a single row vector shared by all, use delta_put(1,:) or delta_put(:)'
        x_data = -delta_put(1,:);

        plot(x_data, vol0(i,:), '-o', 'Color', redCol, 'LineWidth', 1.5, 'MarkerSize', 4, 'MarkerFaceColor', 'w');
        hold on;
        plot(x_data, vol_model0(i,:), '--s', 'Color', greenCol, 'LineWidth', 1.5, 'MarkerSize', 4);

        xlabel('-\Delta_{Put}', 'FontWeight', 'bold');
        ylabel('\sigma_{BS}/y^{-1/2}', 'FontWeight', 'bold');
        title(['\tau = ' num2str(tau_list(i), '%.3f') ' y'], 'FontSize', 10, 'FontWeight', 'bold');
        grid on; box on;

        xlim([min(x_data) max(x_data)]);
        xticks([0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95]);
        set(gca, 'FontSize', 9);

        if i == 1
            h1 = patch(nan, nan, 'w', 'EdgeColor', redCol, 'LineWidth', 1.5);
            h2 = patch(nan, nan, 'w', 'EdgeColor', greenCol, 'LineStyle', '--', 'LineWidth', 1.5);
            legend([h1 h2], {'Market', 'Optimised'}, 'Location', 'best', 'Box', 'off');
        end
    end

    sgtitle('EUR/USD implied volatility smiles (\Delta_{BS}): market vs model ' + string(selected_date), 'FontSize', 14, 'FontWeight', 'bold');

    if ~exist('output', 'dir'), mkdir('output'); end
    print('-dpng', '-r300', 'output/EURUSD_smiles_neg_delta_grid.png');
    savefig('output/EURUSD_smiles_neg_delta_grid.fig');
end

if iter_plot==1
    % Price calibration
    if price_cal == 1 && save_iter_info == 1
        if ~exist('output', 'dir'), mkdir('output'); end

        figure;
        plot(T1.iter, T1.fval, 'LineWidth', 1.5);
        xlabel('Iteration');
        ylabel('Objective function (fval)');
        title('Objective function trend during calibration');
        grid on;
        print('-dpng', '-r300', 'output/iter_price_objective_trend.png');
        savefig('output/iter_price_objective_trend.fig');

        %%% Parameter evolution - first 10
        figure;
        for i = 1:(N*5)
            subplot(ceil(sqrt(N*5)), ceil((N*5) / ceil(sqrt(N*5))), i);
            plot(T1.iter, table2array(T1(:, param_cols(i))), 'LineWidth', 1.2);
            title(param_names_only{i}, 'Interpreter', 'none');
            xlabel('Iteration');
            ylabel('Value');
            grid on;
        end
        sgtitle('Parameter evolution');
        print('-dpng', '-r300', 'output/iter_price_param_evolution_1.png');
        savefig('output/iter_price_param_evolution_1.fig');

        %%% Parameter evolution - remaining
        figure;
        for i = (N*5+1):num_params
            subplot(ceil(sqrt(num_params - N*5)), ceil((num_params - N*5) / ceil(sqrt(num_params - N*5))), i - N*5);
            plot(T1.iter, table2array(T1(:, param_cols(i))), 'LineWidth', 1.2);
            title(param_names_only{i}, 'Interpreter', 'none');
            xlabel('Iteration');
            ylabel('Value');
            grid on;
        end
        sgtitle('Parameter evolution');
        print('-dpng', '-r300', 'output/iter_price_param_evolution_2.png');
        savefig('output/iter_price_param_evolution_2.fig');
        initial_params = table2array(T1(1, param_cols));
        final_params   = table2array(T1(end, param_cols));
        param_change_pct = (final_params - initial_params);

        figure;
        bar(param_change_pct(1:(N*5)));
        xlabel('Parameter index');
        ylabel('Change');
        title('Parameter change from initial to final iteration');
        grid on;
        xticks(1:numel(param_names_only(:,1:(N*5))));
        xticklabels(param_names_only(:,1:(N*5)));
        xtickangle(45);
        print('-dpng', '-r300', 'output/iter_price_param_change_1.png');
        savefig('output/iter_price_param_change_1.fig');

        figure;
        bar(param_change_pct((N*5)+1:end));
        xlabel('Parameter index');
        ylabel('Change');
        title('Parameter change from initial to final iteration');
        grid on;
        xticks(1:numel(param_names_only(:,(N*5)+1:end)));
        xticklabels(param_names_only(:,(N*5)+1:end));
        xtickangle(45);
        print('-dpng', '-r300', 'output/iter_price_param_change_2.png');
        savefig('output/iter_price_param_change_2.fig');

        % correlation with fvalue
        fval   = T1.fval;
        params = table2array(T1(:, param_cols));
        corr_with_fval = corr(params, fval);
        corr_with_fval_clean = corr_with_fval(~isnan(corr_with_fval));
        param_names_clean = param_names_only(~isnan(corr_with_fval));
        figure;
        bar(corr_with_fval_clean);
        xlabel('Parameter');
        ylabel('Correlation with objective function');
        title('Parameter sensitivity (only varying parameters)');
        grid on;
        xticks(1:numel(param_names_clean));
        xticklabels(param_names_clean);
        xtickangle(45);
        yline(0, '--k', 'LineWidth', 1);
        set(gcf, 'Color', 'w');
        set(gca, 'FontSize', 12);
        print('-dpng', '-r300', 'output/iter_price_param_sensitivity.png');
        savefig('output/iter_price_param_sensitivity.fig');
    end

    if vol_cal == 1 && save_iter_info == 1
        if ~exist('output', 'dir'), mkdir('output'); end

        figure;
        plot(T2.iter, T2.fval, 'LineWidth', 1.5);
        xlabel('Iteration');
        ylabel('Objective function (fval)');
        title('Objective function trend during calibration');
        grid on;
        print('-dpng', '-r300', 'output/iter_vol_objective_trend.png');
        savefig('output/iter_vol_objective_trend.fig');

        figure;
        for i = 1:(N*5)
            subplot(ceil(sqrt(N*5)), ceil((N*5) / ceil(sqrt(N*5))), i);
            plot(T2.iter, table2array(T2(:, param_cols(i))), 'LineWidth', 1.2);
            title(param_names_only{i}, 'Interpreter', 'none');
            xlabel('Iteration');
            ylabel('Value');
            grid on;
        end
        sgtitle('Parameter evolution');
        print('-dpng', '-r300', 'output/iter_vol_param_evolution_1.png');
        savefig('output/iter_vol_param_evolution_1.fig');

        %%% Parameter evolution
        figure;
        for i = (N*5+1):num_params
            subplot(ceil(sqrt(num_params - N*5)), ceil((num_params - N*5) / ceil(sqrt(num_params - N*5))), i - N*5);
            plot(T2.iter, table2array(T2(:, param_cols(i))), 'LineWidth', 1.2);
            title(param_names_only{i}, 'Interpreter', 'none');
            xlabel('Iteration');
            ylabel('Value');
            grid on;
        end
        sgtitle('Parameter evolution');
        print('-dpng', '-r300', 'output/iter_vol_param_evolution_2.png');
        savefig('output/iter_vol_param_evolution_2.fig');

        initial_params = table2array(T2(1, param_cols));
        final_params   = table2array(T2(end, param_cols));
        param_change_pct = (final_params - initial_params);

        figure;
        bar(param_change_pct(1:(N*5)));
        xlabel('Parameter index');
        ylabel('Change');
        title('Parameter change from initial to final iteration');
        grid on;
        xticks(1:numel(param_names_only(:,1:(N*5))));
        xticklabels(param_names_only(:,1:(N*5)));
        xtickangle(45);
        print('-dpng', '-r300', 'output/iter_vol_param_change_1.png');
        savefig('output/iter_vol_param_change_1.fig');

        figure;
        bar(param_change_pct((N*5)+1:end));
        xlabel('Parameter index');
        ylabel('Change');
        title('Parameter change from initial to final iteration');
        grid on;
        xticks(1:numel(param_names_only(:,(N*5)+1:end)));
        xticklabels(param_names_only(:,(N*5)+1:end));
        xtickangle(45);
        print('-dpng', '-r300', 'output/iter_vol_param_change_2.png');
        savefig('output/iter_vol_param_change_2.fig');

        % correlation with fvalue
        fval   = T2.fval;
        params = table2array(T2(:, param_cols));
        corr_with_fval = corr(params, fval);
        corr_with_fval_clean = corr_with_fval(~isnan(corr_with_fval));
        param_names_clean = param_names_only(~isnan(corr_with_fval));
        figure;
        bar(corr_with_fval_clean);
        xlabel('Parameter');
        ylabel('Correlation with objective function');
        title('Parameter sensitivity (only varying parameters)');
        grid on;
        xticks(1:numel(param_names_clean));
        xticklabels(param_names_clean);
        xtickangle(45);
        yline(0, '--k', 'LineWidth', 1);
        set(gcf, 'Color', 'w');
        set(gca, 'FontSize', 12);
        print('-dpng', '-r300', 'output/iter_vol_param_sensitivity.png');
        savefig('output/iter_vol_param_sensitivity.fig');
    end
end

%% ATM Plot
if ATM_plot == 1
    % [~, ~, curvATM_guess] = ATM_curves(p0, tau_mat,tau_mat0, K,K0,  theta_mat, S0, Yb_mat, Yt_mat,Yb_mat0, Yt_mat0, N, opflag_mat, mid_col_index);
    [atmVar_opt, skewVar_opt, curvATM_opt] = ATM_curves(p_opt, tau_mat,tau_mat0, K,K0,  theta_mat, S0, Yb_mat, Yt_mat,Yb_mat0, Yt_mat0, N, opflag_mat, mid_col_index);

    % --- FIGURE 1: ATM VARIANCE ---
    figure('Color', 'w', 'Name', 'ATM variance');
    hold on;

    all_vars = [atmVar_market(:); atmVar_guess(:); atmVar_opt(:)];
    min_x = min(tau); max_x = max(tau);
    min_y = min(all_vars); max_y = max(all_vars);
    dx = (max_x - min_x) * 0.05; if dx == 0, dx = 0.05; end
    dy = (max_y - min_y) * 0.05; if dy == 0, dy = 0.05; end
    plot(tau, atmVar_market, '-ro', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'r', 'DisplayName', 'Market');
    plot(tau, atmVar_guess, '--gs', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'g', 'DisplayName', 'Educated guess');
    plot(tau, atmVar_opt, '-.^b', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'b', 'DisplayName', 'Optimised');   
    grid on; box on;
    xlim([0, max_x + dx]);
    ylim([min_y - dy, max_y + dy]);
    xticks(0:tau(end));
    yticks(linspace(0.004,0.006, 5));
    xlabel('\tau/y', 'FontWeight', 'bold');
    ylabel('v_{ATM}', 'FontWeight', 'bold');
    set(gca, 'FontSize', 12);
    title('ATM variance', 'FontSize', 14, 'FontWeight', 'bold');
    legend('Location', 'northwest');
    if ~exist('output', 'dir'), mkdir('output'); end
    print('-dpng', '-r300', 'output/ATM_variance.png');
    savefig('output/ATM_variance.fig');
    hold off;

    % --- FIGURE 2: VARIANCE SKEW ---
    figure('Color', 'w', 'Name', 'Term Structure - Variance Skew');
    hold on;
    all_skew = [skewVar_market(:); atmSkew_guess(:); skewVar_opt(:)];
    min_y = min(all_skew); max_y = max(all_skew);
    dy = (max_y - min_y) * 0.05; if dy == 0, dy = 0.05; end
    plot(tau, skewVar_market, '-ro', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'r', 'DisplayName', 'Market');
    plot(tau, atmSkew_guess, '--gs', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'g', 'DisplayName', 'Educated guess');
    plot(tau, skewVar_opt, '-.^b', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'b', 'DisplayName', 'Optimised');
    grid on; box on;
    xlim([0, max_x + dx]);
    ylim([min_y - dy, max_y + dy]);
    xticks(0:tau(end));
    yticks(linspace(-0.016,-0.004, 5));
    xlabel('\tau/y', 'FontWeight', 'bold');
    ylabel('\psi_{ATM}', 'FontWeight', 'bold');
    set(gca, 'FontSize', 12);
    title('ATM skew', 'FontSize', 14, 'FontWeight', 'bold');
    legend('Location', 'northwest');
    print('-dpng', '-r300', 'output/ATM_skew.png');
    savefig('output/ATM_skew.fig');
    hold off;

    % --- FIGURE 3: VARIANCE CURVATURE ---
    figure('Color', 'w', 'Name', 'Term Structure - ATM Curvature');
    hold on;
    all_curv = [curvATM_market(:); curvATM_opt(:)];
    min_y = min(all_curv); max_y = max(all_curv);
    dy = (max_y - min_y) * 0.05; if dy == 0, dy = 0.05; end
    plot(tau, curvATM_market, '-ro', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'r', 'DisplayName', 'Market');
    %plot(tau, curvATM_guess, '--gs', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'g', 'DisplayName', 'Educated guess');
    plot(tau, curvATM_opt, '-.^b', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'b', 'DisplayName', 'Optimised');

    grid on; box on;
    xlim([0, max_x + dx]);
    ylim([min_y - dy, max_y + dy]);
    xticks(0:tau(end));
    yticks(linspace(0.05,0.55, 5));
    xlabel('\tau/y', 'FontWeight', 'bold');
    ylabel('\gamma_{ATM}', 'FontWeight', 'bold');
    set(gca, 'FontSize', 12);
    title('ATM curvature', 'FontSize', 14, 'FontWeight', 'bold');
    legend('Location', 'best');
    print('-dpng', '-r300', 'output/ATM_curvature.png');
    savefig('output/ATM_curvature.fig');
    hold off;

end
