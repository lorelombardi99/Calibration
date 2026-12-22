
% select starting maturities (tau)
%TauStart = 2; %tau = 1/52
% TauStart = 3; %tau =2/52
% TauStart = 4; %tau =3/52
%TauStart = 5; %tau =1/12

%select ending maturities (tau)
%TauEnd = 17; % tau > 5y #Try this
%TauEnd = 18; % tau > 6y
%TauEnd = 19; % tau > 7y
%TauEnd = 20; % tau > 10y
%TauEnd = 21; % tau > 15y
%TauEnd = 24; % tau > 30y

vol0 = vol0(TauStart:TauEnd,:);
tau = tau(TauStart:TauEnd);
Yb   =   Yb(TauStart-1:TauEnd-1);
Yt   =   Yt(TauStart-1:TauEnd-1);

% Vol surface with ATM column duplicated
mid_col_index = ceil(size(vol0,2)/2); % = length(delta)/2
vol = [vol0(:,1:mid_col_index) vol0(:,mid_col_index:end)];
fprintf('Size of vol0: %d x %d\n',size(vol0))
fprintf('Size of vol:  %d x %d\n',size(vol))

[X,Y] = meshgrid(-delta_put,tau);
selected_date.Format = 'dd MMM yyyy';

if plot_dataprep==1
    figure('Name', 'EURUSD volatility surface');
    hold on;
    min_z = min(vol0(:)); max_z = max(vol0(:));
    dz = (max_z - min_z) * 0.05; if dz == 0, dz = 0.05; end
    mesh(X, Y, vol0, 'FaceAlpha', 0.5, LineWidth= 1.5);
    grid on; box on; view(40, 25); rotate3d on;
    zlim([min_z , max_z + dz]);
    xlabel('\Delta_{BS}', 'FontWeight', 'bold');
    ylabel('\tau/y', 'FontWeight', 'bold');
    zlabel('\sigma_{BS}/y^{-1/2}', 'FontWeight', 'bold');
    xticks([0.05, 0.1, 0.15, 0.25, 0.35, 0.5, 0.65, 0.75, 0.85, 0.9, 0.95]);
    zticks(min(ylim):0.01:max(zlim));
    ylim([0,tau(end)])
    set(gca, 'FontSize', 12);
    xticklabels({'-0.05','','-0.15','-0.25','-0.35','ATM','0.35','0.25','0.15','','0.05'});
    title('EUR/USD implied volatility ' + string(selected_date), 'FontSize', 14, 'FontWeight', 'bold');
    if ~exist('output', 'dir'), mkdir('output'); end
    print('-dpng', '-r300', 'output/EURUSD_volatility_surface_delta.png');
    savefig('output/EURUSD_volatility_surface_neg_delta_inverted.fig');
    hold off;
end

% Matrices of times to expiry and yields
tau_mat = repmat(tau,1,size(vol,2));
Yb_mat = repmat(Yb,1,size(vol,2));
Yt_mat = repmat(Yt,1,size(vol,2));

% Matrices of Black-Scholes deltas and call/put indicators
delta_mat = repmat(delta,size(vol,1),1);
theta_mat = repmat(theta,size(vol,1),1);
opflag_mat = repmat(optflag,size(vol,1),1);

% Matrices of strikes and option prices
% K = garmankohlhagen(S0,theta_mat.*delta_mat,vol,Yt_mat,Yb_mat,tau_mat,theta_mat,2);
% V = garmankohlhagen(S0,K,vol,Yt_mat,Yb_mat,tau_mat,theta_mat,0);

% Compute strikes from Black-Scholes spot deltas
Ks = S0*exp(-theta_mat.*norminv(exp(Yb_mat.*tau_mat).*theta_mat.*delta_mat,0,1) ...
    .*vol.*sqrt(tau_mat)+(Yt_mat-Yb_mat+0.5.*vol.^2).*tau_mat);
% Ks2 = S0.*exp(-theta_mat.*norminv(exp(Yb.*tau)*(theta.*delta) ...
%    .*vol.*sqrt(tau)+(Yt-Yb+0.5.*vol.^2).*tau);

% Compute strikes from Black-Scholes forward deltas
Kf = S0*exp(-theta_mat.*norminv(theta_mat.*delta_mat,0,1) ...
    .*vol.*sqrt(tau_mat)+(Yt_mat-Yb_mat+0.5.*vol.^2).*tau_mat);
% Kf2 = S0.*exp(-theta_mat.*norminv(theta.*delta ...
%    .*vol.*sqrt(tau)+(Yt-Yb+0.5.*vol.^2).*tau);

% Compute strikes from Black-Scholes spot deltas for tau < 1 year and
% from forward deltas for tau >= 1 year; Clark (2011), Chapter 3
% K = (tau_mat<1).*Ks + (tau_mat>=1).*Kf;
K = [Ks(1:sum(tau<1),:); Kf(sum(tau<1)+1:end,:)];

% Compute ATM strikes from fair forward prices
% K(:,floor(end/2):floor(end/2)+1) = S0*exp((Yt-Yb).*tau);

% Compute ATM strikes from delta-neutral straddles, i.e. such that
% Delta(put,K_ATM) + Delta(call,K_ATM) = 0 <=> N(d1) = N(-d1)
K(:,floor(end/2):floor(end/2)+1) ...
    = S0*exp((Yt-Yb+0.5*vol(:,floor(end/2):floor(end/2)+1).^2).*tau);

% Check K_ATM_DNS
% vol_ATM = vol(:,floor(end/2)+1);
% K_ATM_DNS = S0*exp((Yt-Yb+vol_ATM.^2/2).*tau);
% d1_ATM_DNS = (log(S0./K_ATM_DNS)+(Yt-Yb+0.5.*vol_ATM.^2).*tau)./(vol_ATM.*sqrt(tau));
% delta_put_ATM_DNS = -normcdf(-d1_ATM_DNS);
% delta_call_ATM_DNS = normcdf(d1_ATM_DNS);
% % [vol_ATM K_ATM_DNS d1_ATM_DNS delta_put_ATM_DNS delta_call_ATM_DNS ...
% %    delta_put_ATM_DNS+delta_call_ATM_DNS]
% format long
% [d1_ATM_DNS delta_put_ATM_DNS delta_call_ATM_DNS delta_put_ATM_DNS+delta_call_ATM_DNS]

% Compute Black-Scholes option prices
%d1 = theta_mat.*norminv(theta_mat.*delta_mat.*exp(Yb_mat.*tau_mat),0,1);
d1 = (log(S0./K)+(Yt_mat-Yb_mat+0.5*vol.^2).*tau_mat)./(vol.*sqrt(tau_mat));
d2 = d1 - vol.*sqrt(tau_mat);
V = theta_mat.*(S0*exp(-Yb_mat.*tau_mat).*normcdf(theta_mat.*d1,0,1) ...
               -K.*exp(-Yt_mat.*tau_mat).*normcdf(theta_mat.*d2,0,1));
fprintf('Size of V:    %d x %d\n',size(V))

% Vega estimation
vega = S0 .*exp(-Yb_mat.*tau_mat).* sqrt(tau_mat) .* normpdf(d1);
vol_BS = vol0( sum(tau == 1), 6 );

% 1y ATM vol
if plot_dataprep==1
    figure('Name', 'EURUSD volatility BSM');
    hold on;
    min_z = min(vol0(:)); max_z = max(vol0(:));
    dz = (max_z - min_z) * 0.05; if dz == 0, dz = 0.05; end
    mesh(X, Y, vol0, 'FaceAlpha', 0.5, 'LineWidth', 1.5, 'DisplayName', 'Market');
    vol_BS = vol0(10,6);
    mesh(X, Y, ones(size(vol0))*vol_BS, 'LineStyle', '--', 'LineWidth', 1.5, 'FaceAlpha', 0.5, 'DisplayName', '1y ATM');
    grid on; box on; view(40, 25); rotate3d on;
    zlim([min_z , max_z + dz]);
    xlabel('\Delta_{BS}', 'FontWeight', 'bold');
    ylabel('\tau/y', 'FontWeight', 'bold');
    ylim([0,tau(end)])
    zlabel('\sigma_{BS}/y^{-1/2}', 'FontWeight', 'bold');
    xticks([0.05, 0.1, 0.15, 0.25, 0.35, 0.5, 0.65, 0.75, 0.85, 0.9, 0.95]);
    xticklabels({'-0.05','','-0.15','-0.25','-0.35','ATM','0.35','0.25','0.15','','0.05'});
    set(gca, 'FontSize', 12);
    legend('Location', 'northwest'); 
    title('EUR/USD implied volatility ' + string(selected_date), 'FontSize', 14, 'FontWeight', 'bold');
    if ~exist('output', 'dir'), mkdir('output'); end
    print('-dpng', '-r300', 'output/EURUSD_volatility_surface_BSM.png');
    savefig('output/EURUSD_volatility_surface_BSM.fig');
    hold off;
end

% Compute Black-Scholes option prices with constant volatility 
d1 = (log(S0./K)+(Yt_mat-Yb_mat+0.5*vol_BS^2).*tau_mat)./(vol_BS*sqrt(tau_mat));
d2 = d1 - vol_BS*sqrt(tau_mat);
V_BS = theta_mat.*(S0*exp(-Yb_mat.*tau_mat).*normcdf(theta_mat.*d1,0,1) ...
                  -K.*exp(-Yt_mat.*tau_mat).*normcdf(theta_mat.*d2,0,1));

% Average middle columns of V and V_BS
V0 = [V(:,1:mid_col_index-1) ...
     (V(:,mid_col_index)+V(:,mid_col_index+1))/2 ...
      V(:,mid_col_index+2:end)];
V_BS0 = [V_BS(:,1:mid_col_index-1) ...
        (V_BS(:,mid_col_index)+V_BS(:,mid_col_index+1))/2 ...
         V_BS(:,mid_col_index+2:end)];

if plot_dataprep==1
    figure('Name', 'EURUSD option price surface');
    hold on;
    min_z = min(V0(:)); max_z = max(V0(:));
    dz = (max_z - min_z) * 0.05; if dz == 0, dz = 0.05; end
    mesh(X, Y, V0, 'FaceAlpha', 0.5, 'LineWidth', 1.5);
    grid on; box on; view(40, 25); rotate3d on;
    zlim([min_z , max_z + dz]);
    xlabel('\Delta_{BS}', 'FontWeight', 'bold');
    ylabel('\tau/y', 'FontWeight', 'bold');
    ylim([0,tau(end)])
    zlabel('V/$', 'FontWeight', 'bold');
    zticks(min(ylim):0.02:max(zlim));
    xticks([0.05, 0.1, 0.15, 0.25, 0.35, 0.5, 0.65, 0.75, 0.85, 0.9, 0.95]);
    xticklabels({'-0.05','','-0.15','-0.25','-0.35','ATM','0.35','0.25','0.15','','0.05'});
    set(gca, 'FontSize', 12);
    title('EUR/USD option price ' + string(selected_date), 'FontSize', 14, 'FontWeight', 'bold');
    if ~exist('output', 'dir'), mkdir('output'); end
    print('-dpng', '-r300', 'output/EURUSD_price_surface.png');
    savefig('output/EURUSD_price_surface.fig');
    hold off;
end

if plot_dataprep==1
    figure('Name', 'EURUSD Price Fit');
    hold on;
    min_z = min([V0(:); V_BS0(:)]); max_z = max([V0(:); V_BS0(:)]);
    dz = (max_z - min_z) * 0.05; if dz == 0, dz = 0.05; end
    mesh(X, Y, V0, 'FaceAlpha', 0.5, 'DisplayName', 'Market');
    mesh(X, Y, V_BS0, 'LineStyle', '--', 'FaceAlpha', 0.5, 'DisplayName', 'BS 1y ATM vol');
    grid on; box on; view(40, 25); rotate3d on;
    zlim([min_z , max_z + dz]);
    xlabel('\Delta_{BS}', 'FontWeight', 'bold');
    ylabel('\tau/y', 'FontWeight', 'bold');
    zlabel('V/$', 'FontWeight', 'bold');
    ylim([0,tau(end)]) 
    xticks([0.05, 0.1, 0.15, 0.25, 0.35, 0.5, 0.65, 0.75, 0.85, 0.9, 0.95]);
    zticks(min(ylim):0.01:max(zlim));
    xticklabels({'-0.05','','-0.15','-0.25','-0.35','ATM','0.35','0.25','0.15','','0.05'});
    set(gca, 'FontSize', 12);
    title('EUR/USD option price ' + string(selected_date), 'FontSize', 14, 'FontWeight', 'bold');
    legend('Location', 'northwest');
    if ~exist('output', 'dir'), mkdir('output'); end
    print('-dpng', '-r300', 'output/EURUSD_price_surface_fit.png');
    savefig('output/EURUSD_price_surface_fit.fig');
    hold off;
end

% Delete duplicate ATM
tau_mat0   = tau_mat(:, [1:mid_col_index, mid_col_index+2:end]);
K0         = K(:,       [1:mid_col_index, mid_col_index+2:end]);
theta_mat0 = theta_mat(:, [1:mid_col_index, mid_col_index+2:end]);
delta_mat0 = delta_mat(:,  [1:mid_col_index, mid_col_index+2:end]);
opflag_mat0 = opflag_mat(:,  [1:mid_col_index, mid_col_index+2:end]);
Yb_mat0    = Yb_mat(:,  [1:mid_col_index, mid_col_index+2:end]);
Yt_mat0    = Yt_mat(:,  [1:mid_col_index, mid_col_index+2:end]);
vega0 = [vega(:,1:mid_col_index-1) ...
     (vega(:,mid_col_index)+vega(:,mid_col_index+1))/2 ...
      vega(:,mid_col_index+2:end)];
mid_col_index = ceil(size(vol0,2)/2); % = length(delta)/2
x = log(K0 ./ S0);
xF = x - (Yt_mat0 - Yb_mat0) .* tau_mat0;

if plot_dataprep==1
    figure('Name', 'Non-uniform Strike Grid');
    hold on;
    min_x = min(K0(:)); max_x = max(K0(:));
    min_y = min(tau_mat0(:)); max_y = max(tau_mat0(:));
    dx = (max_x - min_x) * 0.05; dy = (max_y - min_y) * 0.05;
    scatter(K0(:), tau_mat0(:), 15, 'filled', 'r');
    [nRows, nCols] = size(K0);
    for i = 1:nRows, plot(K0(i,:), tau_mat0(i,:), 'b--', 'LineWidth', 0.8); end
    for j = 1:nCols, plot(K0(:,j), tau_mat0(:,j), 'b--', 'LineWidth', 0.8); end
    grid on; box on;
    xlim([min_x - dx, max_x + dx]); ylim([min_y - dy, max_y + dy]);
    xlabel('K', 'FontWeight', 'bold');
    ylabel('\tau/y', 'FontWeight', 'bold');
    ylim([0,tau(end)])
    set(gca, 'FontSize', 12);
    title('Non-uniform Strike Grid ' + string(selected_date), 'FontSize', 14, 'FontWeight', 'bold');
    if ~exist('output', 'dir'), mkdir('output'); end
    print('-dpng', '-r300', 'output/EURUSD_strike_grid.png');
    savefig('output/EURUSD_strike_grid.fig');
    hold off;
end

if plot_dataprep == 1
    figure('Name', 'EURUSD Price ');
    hold on;
    min_z = min(V0(:)); max_z = max(V0(:));
    dz = (max_z - min_z) * 0.05; if dz == 0, dz = 0.05; end 
    mesh(K0, tau_mat0, V0, 'FaceAlpha', 0.5, LineWidth=1.5);
    grid on; box on; view(40, 25); rotate3d on;
    zlim([min_z , max_z + dz]);
    xlabel('K/$', 'FontWeight', 'bold'); 
    ylabel('\tau/y', 'FontWeight', 'bold'); 
    zlabel('V/$', 'FontWeight', 'bold');
    ylim([0,tau(end)])
    zticks(min(ylim):0.02:max(zlim));
    set(gca, 'FontSize', 12);
    title('EUR/USD option price ' + string(selected_date), 'FontSize', 14, 'FontWeight', 'bold');
    if ~exist('output', 'dir'), mkdir('output'); end
    print('-dpng', '-r300', 'output/EURUSD_price_surface_grid.png');
    savefig('output/EURUSD_price_surface_grid.fig');
    hold off;
end

if plot_dataprep == 1
    figure('Name', 'EURUSD Volatility Grid');
    hold on;
    min_z = min(vol0(:)); max_z = max(vol0(:));
    dz = (max_z - min_z) * 0.05; if dz == 0, dz = 0.05; end
    mesh(K0, tau_mat0, vol0, 'FaceAlpha', 0.5, LineWidth=1.5);
    grid on; box on; view(40, 25); rotate3d on;
    zlim([min_z , max_z + dz]);
    xlabel('K/$', 'FontWeight', 'bold'); 
    ylabel('\tau/y', 'FontWeight', 'bold'); 
    zlabel('\sigma_{BS}/y^{-1/2}', 'FontWeight', 'bold');
    ylim([0,tau(end)])
    zticks(min(ylim):0.01:max(zlim));
    set(gca, 'FontSize', 12);
    title('EUR/USD implied volatility ' + string(selected_date), 'FontSize', 14, 'FontWeight', 'bold');
    if ~exist('output', 'dir'), mkdir('output'); end
    print('-dpng', '-r300', 'output/EURUSD_vol_surface_grid.png');
    savefig('output/EURUSD_vol_surface_grid.fig');
    hold off;
end

% ATM Plot
[nTau, nX] = size(vol0);
atm_col = (nX + 1)/2; 
atmVar= vol0(:, atm_col).^2;
F0 = (S0 .* exp((Yt_mat0 - Yb_mat0) .* tau_mat0));
X = log(K0./F0);
dsigma2_dX_atm = zeros(nTau,1);

%Variance skew
for i = 1:nTau
    % Previous and next X values
    X_prev = X(i, atm_col-1);
    X_next = X(i, atm_col+1);
    % Corresponding volatilities
    vol_prev = vol0(i, atm_col-1).^2;
    vol_next = vol0(i, atm_col+1).^2;
    % Central difference derivative
    dsigma2_dX_atm(i) = (vol_next - vol_prev) / (X_next - X_prev);
end

%% Variance curvature 
d2sigma2_dX2_atm = zeros(nTau,1);
for i = 1:nTau
    % Previous, current, and next X
    X_prev = X(i, atm_col-1);
    X_next = X(i, atm_col+1);
    X_curr = X(i, atm_col);
    % Corresponding vols
    vol_prev = vol0(i, atm_col-1).^2;
    vol_curr = vol0(i, atm_col).^2;
    vol_next = vol0(i, atm_col+1).^2;
    % Step sizes
    h_prev = X_curr - X_prev;
    h_next = X_next - X_curr;
    % Central difference (non-uniform step)
    d2sigma2_dX2_atm(i) = 2 * ( (vol_prev - vol_curr)/(h_prev*(h_prev+h_next)) ...
                              + (vol_next - vol_curr)/(h_next*(h_prev+h_next)) );
end

tau = tau_mat0(:, atm_col);
tau = tau(:);
atmVar_market = atmVar(:);
skewVar_market = dsigma2_dX_atm(:);
curvATM_market = d2sigma2_dX2_atm(:);
