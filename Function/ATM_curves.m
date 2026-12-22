function [atmVar_model, skewVar_model, curvATM_model]=ATM_curves(p, tau_mat,tau_mat0, K,K0,  theta_mat, S0, Yb_mat, Yt_mat,Yb_mat0, Yt_mat0, N, opflag_mat, mid_col_index)

V_model = pricer(p, tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, N);
V_model(isnan(V_model) | V_model < 0) = 1e-06;
vol_model = blsimpv(S0, K, Yt_mat, tau_mat, V_model, 'Yield', Yb_mat, 'Class', opflag_mat);
vol_model = [vol_model(:,1:mid_col_index-1) ...
                 (vol_model(:,mid_col_index)+vol_model(:,mid_col_index+1))/2 ...
                  vol_model(:,mid_col_index+2:end)];

[nTau, nX] = size(vol_model);
atm_col = (nX + 1)/2; 
F0 = (S0 .* exp((Yt_mat0 - Yb_mat0) .* tau_mat0));
X = log(K0./F0);

atmVar_model= vol_model(:, atm_col).^2;
dsigma2_dX_atm = zeros(nTau,1);
%Variance skew
for i = 1:nTau
    % Previous and next X values
    X_prev = X(i, atm_col-1);
    X_next = X(i, atm_col+1);
    % Corresponding volatilities
    vol_prev = vol_model(i, atm_col-1).^2;
    vol_next = vol_model(i, atm_col+1).^2;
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
    vol_prev = vol_model(i, atm_col-1).^2;
    vol_curr = vol_model(i, atm_col).^2;
    vol_next = vol_model(i, atm_col+1).^2;
    
    % Step sizes
    h_prev = X_curr - X_prev;
    h_next = X_next - X_curr;
    
    % Central difference (non-uniform step)
    d2sigma2_dX2_atm(i) = 2 * ( (vol_prev - vol_curr)/(h_prev*(h_prev+h_next)) ...
                              + (vol_next - vol_curr)/(h_next*(h_prev+h_next)) );
end

atmVar_model = atmVar_model(:);
skewVar_model = dsigma2_dX_atm(:);
curvATM_model = d2sigma2_dX2_atm(:);