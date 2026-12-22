%% Full call and put surfaces, raw and vega-weighted
[X_put, Y_put]   = meshgrid(-delta_put, tau);   
[X_call, Y_call] = meshgrid( delta_put, tau);   

%%BS prices
d1 = (log(S0./K) + (Yt_mat - Yb_mat + 0.5*vol.^2).*tau_mat) ./ (vol.*sqrt(tau_mat));
d2 = d1 - vol.*sqrt(tau_mat);
V_call = S0.*exp(-Yb_mat.*tau_mat).*normcdf(d1) - K.*exp(-Yt_mat.*tau_mat).*normcdf(d2);
V_put  = -S0.*exp(-Yb_mat.*tau_mat).*normcdf(-d1) + K.*exp(-Yt_mat.*tau_mat).*normcdf(-d2);
mid_col_index = ceil(size(V_call,2)/2);  

V_call = [ V_call(:,1:mid_col_index-1),(V_call(:,mid_col_index)+V_call(:,mid_col_index+1))/2,V_call(:,mid_col_index+2:end) ];

V_put  = [ V_put(:,1:mid_col_index-1), (V_put(:,mid_col_index)+V_put(:,mid_col_index+1))/2,V_put(:,mid_col_index+2:end) ];


figure('Color', 'w', 'Name', 'EURUSD option price surface');
hold on;
mesh(X_put(:,1:6), Y_put(:,1:6), V_put(:,1:6), 'FaceAlpha', 0.5, 'EdgeColor', 'r', 'LineWidth', 1.5);
mesh(X_put(:,6:end), Y_put(:,6:end), V_put(:,6:end), 'FaceAlpha', 0.5, 'EdgeColor', 'r', 'LineStyle', '--', 'LineWidth', 1.5);
mesh(-X_call(:,1:6), Y_call(:,1:6), V_call(:,1:6), 'FaceAlpha', 0.5, 'EdgeColor', 'g', 'LineStyle', '--', 'LineWidth', 1.5);
mesh(-X_call(:,6:end), Y_call(:,6:end), V_call(:,6:end), 'FaceAlpha', 0.5, 'EdgeColor', 'g', 'LineWidth', 1.5);

grid on; box on; view(40, 25); rotate3d on;
xlabel('\Delta_{BS}', 'FontWeight', 'bold');
ylabel('\tau/y', 'FontWeight', 'bold');
zlabel('V/$', 'FontWeight', 'bold');
zticks(linspace(0, max(zlim), 5));
xticks([0.05 0.10 0.15 0.25 0.35 0.50 0.65 0.75 0.85 0.90 0.95]);
xticklabels({'-0.05','','-0.15','-0.25','-0.35','ATM','0.35','0.25','0.15','','0.05'});
h1 = patch(nan, nan, 'w', 'EdgeColor', 'r', 'LineWidth', 1.5);
h2 = patch(nan, nan, 'w', 'EdgeColor', 'g', 'LineWidth', 1.5);
legend([h1 h2], {'Put', 'Call'}, 'Location', 'northeast', 'Box', 'off');

title('EUR/USD option price', 'FontSize', 14, 'FontWeight', 'bold');
set(gca, 'FontSize', 12);

if ~exist('output', 'dir'), mkdir('output'); end
print('-dpng', '-r300', 'output/EURUSD_price_surface_put_call.png');
savefig('output/EURUSD_price_surface_put_call.fig');
hold off;

figure('Color', 'w', 'Name', 'EURUSD option price surface vega weighted');
hold on;
mesh(X_put(:,1:6), Y_put(:,1:6), V_put(:,1:6)./vega0(:,1:6), 'FaceAlpha', 0.5, 'EdgeColor', 'r', 'LineWidth', 1.5);
mesh(X_put(:,6:end), Y_put(:,6:end), V_put(:,6:end)./vega0(:,6:end), 'FaceAlpha', 0.5, 'EdgeColor', 'r', 'LineStyle', '--', 'LineWidth', 1.5);
mesh(-X_call(:,1:6), Y_call(:,1:6), V_call(:,1:6)./vega0(:,1:6), 'FaceAlpha', 0.5, 'EdgeColor', 'g', 'LineStyle', '--', 'LineWidth', 1.5);
mesh(-X_call(:,6:end), Y_call(:,6:end), V_call(:,6:end)./vega0(:,6:end), 'FaceAlpha', 0.5, 'EdgeColor', 'g', 'LineWidth', 1.5);

grid on; box on; view(40, 25); rotate3d on;
xlabel('\Delta_{BS}', 'FontWeight', 'bold');
ylabel('\tau/y', 'FontWeight', 'bold');
zlabel('V / \nu', 'FontWeight', 'bold');
zticks(linspace(0, max(zlim), 5));

x_values = [0.05 0.10 0.15 0.25 0.35 0.50 0.65 0.75 0.85 0.90 0.95];
xticks(x_values);
xticklabels({'-0.05','','-0.15','-0.25','-0.35','ATM','0.35','0.25','0.15','','0.05'});

title('EUR/USD option price vega weighted', 'FontSize', 14, 'FontWeight', 'bold');
set(gca, 'FontSize', 12);

h1 = patch(nan, nan, 'w', 'EdgeColor', 'r', 'LineWidth', 1.5);
h2 = patch(nan, nan, 'w', 'EdgeColor', 'g', 'LineWidth', 1.5);
legend([h1 h2], {'Put', 'Call'}, 'Location', 'northeast', 'Box', 'off');

if ~exist('output', 'dir'), mkdir('output'); end
print('-dpng', '-r300', 'output/EURUSD_price_surface_vega_weighted.png');
savefig('output/EURUSD_price_surface_vega_weighted.fig');
hold off;

V_put_n = V_put./vega0;
V_call_n= V_call./vega0;

fprintf('--- RAW VALUES ---\n');
fprintf('V_put   min: %.6f   max: %.6f\n',  min(V_put(:)),  max(V_put(:)));
fprintf('V_call  min: %.6f   max: %.6f\n',  min(V_call(:)), max(V_call(:)));

fprintf('\n--- NORMALISED BY VEGA0 ---\n');
fprintf('V_put/vega0   min: %.6f   max: %.6f\n',  min(V_put_n(:)),  max(V_put_n(:)));
fprintf('V_call/vega0  min: %.6f   max: %.6f\n',  min(V_call_n(:)), max(V_call_n(:)));


