function[p_guess ,atmVar_guess ,atmSkew_guess] = InitialGuess(vol0,S0, Yt_mat0, Yb_mat0, tau_mat0, K0, Yt_mat, Yb_mat,opflag_mat, tau_mat,theta_mat,mid_col_index, K, N)

tic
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

tau= tau_mat0(:, atm_col);
tau = tau(:);
atmVar = atmVar(:);
skewVar = dsigma2_dX_atm(:);

%%Fit Atm variance
% Step 1: Initial guess
theta0 = atmVar(end);                
v0_0   = atmVar(1);  
lambda0 = log(atmVar(end) / (atmVar(1) )) / (tau(end) - tau(1));

% Step 2: ATM VARIANCE FUNCTION
atmFun = @(theta,v0,lambda,t)  (v0-theta) * (1 - exp(-lambda*t))./(lambda*t) + theta;
atmType = fittype(atmFun, 'independent', 't', 'coefficients', {'theta','v0','lambda'});
% Step 3: Fit
fitATM = fit(tau, atmVar, atmType, ...
             'StartPoint', [theta0, v0_0, lambda0], ...
             'Lower',      [0, 0, 0], ...
             'Upper',      [max(vol0(:).^2), max(vol0(:).^2), 5]);
theta_est = fitATM.theta;
v0_est    = fitATM.v0;  
lambda_est = fitATM.lambda;


% Fit skew 
skewFun = @(sigma_rho,T) ...
    (sigma_rho) ./ (lambda_est .* T) .* ...
    (1 - (1 - exp(-lambda_est .* T)) ./ (lambda_est .* T));
skewType = fittype(skewFun, ...
    'independent','T', ...
    'coefficients',{'sigma_rho'});
% Fit skew
fitSkew = fit(tau, skewVar, skewType, ...
    'StartPoint',-0.03, ...
    'Lower',-0.5, ...
    'Upper',lambda_est);

sigma_rho_est = fitSkew.sigma_rho;
% if  == 1 
kappa_est = lambda_est + 0.5 * sigma_rho_est;
vbar_est  = theta_est * lambda_est / kappa_est;


if N ==1
    sigma_min = 0.005;
    sigma_max = 1;
    sgn = sign(sigma_rho_est);
    rho_low  = sgn * abs(sigma_rho_est) / sigma_max;
    rho_high = sgn * min(abs(sigma_rho_est) / sigma_min, 1);
    rho_min = min(rho_low, rho_high);
    rho_max = max(rho_low, rho_high);
    Nsim = 100;
    rho_sim = linspace(rho_min, rho_max, Nsim+2); 
    rho_sim = rho_sim(2:end-1)';                   
    loss_all = zeros(Nsim,1);
    
    parfor i = 1:length(rho_sim)
        rho_try = rho_sim(i);
        sigma_try = sigma_rho_est / rho_try;  % prendi modulo se necessario
        p_try = [kappa_est, vbar_est, sigma_try, rho_try, v0_est];
        % Skip candidates for which the moments of the pricer are not finite
        % up to the longest maturity (see momentConstraint.m); same
        % admissibility check as random_start.m's rejection sampling.
        if any(momentConstraint(p_try(:), N, max(tau_mat(:))) > 0)
            loss_all(i) = Inf;
            continue
        end
        V_try = pricer(p_try, tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, N, 0); % deterministic rates
        vol_try = blsimpv(S0, K, Yt_mat, tau_mat, V_try, 'Yield', Yb_mat, 'Class', opflag_mat);
        vol_try = [vol_try(:,1:mid_col_index-1) ...
                     (vol_try(:,mid_col_index)+vol_try(:,mid_col_index+1))/2 ...
                      vol_try(:,mid_col_index+2:end)];
        loss_all(i) = sqrt(sum((vol_try(:) - vol0(:)).^2) / numel(vol_try));
    
    end
    
    [loss_min, idx_best] = min(loss_all);
    rho_opt   = rho_sim(idx_best);
    sigma_opt = sigma_rho_est / rho_opt;
    %p_best = [kappa_est, vbar_est, sigma_best, rho_best, v0_est];
    fprintf('Best rho: %.4f, sigma: %.4f, loss: %.8f\n', rho_opt, sigma_opt, loss_min);
end






if N== 2

    lb = [0.1*min(vol0(:).^2),   0.1*min(vol0(:).^2), 0, ...     % v01, theta1, lambda1
    0.1*min(vol0(:).^2),   0.1*min(vol0(:).^2), 0 ];    % v02, theta2, lambda2
                                       
    ub = [max(vol0(:)).^2, max(vol0(:)).^2, 5, ... % v01, theta1, lambda1
        max(vol0(:)).^2, max(vol0(:)).^2, 5];  % v02, theta2, lambda2
    x0 = [ ...
    v0_est,    theta_est,   0.1*lambda_est, ... 
    v0_est,    theta_est,   lambda_est, ... 
    ];                              
    atmDoubleFun = @(p, T) atmFun(p(2),p(1),p(3),T) + ...
                       atmFun(p(5),p(4),p(6),T);
    options_fit = optimoptions('fmincon', 'Display', 'off', 'Algorithm', 'sqp');
    obj_fit = @(p) sqrt(sum((atmDoubleFun(p, tau) - atmVar).^2));
    p_opt = fmincon(obj_fit, x0, [], [], [], [], lb, ub, [], options_fit);
    v01_est = p_opt(1); theta1_est = p_opt(2); lambda1_est = p_opt(3);
    v02_est = p_opt(4); theta2_est = p_opt(5); lambda2_est = p_opt(6);
    %% Skew fit 
    skewFun = @(sigma_rho, lambda, T) ...
     sigma_rho ./ (lambda .* T) .* ...
    (1 - (1 - exp(-lambda .* T))./(lambda .* T));
    skewDouble = @(p, T) ...
    skewFun(p(1), lambda1_est, T) + ...
    skewFun(p(2), lambda2_est, T);
    % bounds
    lb = [-0.5 -0.5];
    ub = [lambda1_est lambda2_est];
    p0_skew = [sigma_rho_est, sigma_rho_est];
    opts_skew = optimoptions('fmincon', 'Display', 'off', 'Algorithm', 'sqp');
    obj_fit_skew = @(p) sqrt(sum(( skewDouble(p, tau) - skewVar).^2));
    p_opt_skew = fmincon(obj_fit_skew, p0_skew, [], [], [], [], lb, ub, [], opts_skew);
    
    sigma_rho1_est = p_opt_skew(1);
    sigma_rho2_est = p_opt_skew(2);

    kappa1_est = lambda1_est + 0.5 * sigma_rho1_est;
    vbar1_est  = theta1_est * lambda1_est / kappa1_est;
    kappa2_est = lambda2_est + 0.5 * sigma_rho2_est;
    vbar2_est  = theta2_est * lambda2_est / kappa2_est;

    sigma_min = 0.005;
    sigma_max = 1;
    sgn1 = sign(sigma_rho1_est);
    sgn2 = sign(sigma_rho2_est);
    % rho1
    [rho1_low, rho1_high] = deal( ...
        sgn1*abs(sigma_rho1_est)/sigma_max, ...
        sgn1*min(abs(sigma_rho1_est)/sigma_min,1) );    
    % rho2
    [rho2_low, rho2_high] = deal( ...
        sgn2*abs(sigma_rho2_est)/sigma_max, ...
        sgn2*min(abs(sigma_rho2_est)/sigma_min,1) );
    Ngrid = 10;   
    rho1_vec = linspace(min(rho1_low,rho1_high), max(rho1_low,rho1_high), Ngrid+2);
    rho2_vec = linspace(min(rho2_low,rho2_high), max(rho2_low,rho2_high), Ngrid+2);

    rho1_vec = rho1_vec(2:end-1);
    rho2_vec = rho2_vec(2:end-1);

    [RHO1, RHO2] = ndgrid(rho1_vec, rho2_vec);

    rho1_all = RHO1(:);
    rho2_all = RHO2(:);
    
    Ntot = numel(rho1_all);

    loss_vec = zeros(Ntot,1);
    
    parfor k = 1:Ntot
    
        rho1_try = rho1_all(k);
        rho2_try = rho2_all(k);
    
        sigma1_try = sigma_rho1_est / rho1_try;
        sigma2_try = sigma_rho2_est / rho2_try;
    
        p_try = [ ...
            kappa1_est, kappa2_est, ...
            vbar1_est,  vbar2_est, ...
            sigma1_try, sigma2_try, ...
            rho1_try,   rho2_try, ...
            v01_est,    v02_est ];

        % Skip candidates for which the moments of the pricer are not finite
        % up to the longest maturity (see momentConstraint.m); same
        % admissibility check as random_start.m's rejection sampling.
        if any(momentConstraint(p_try(:), N, max(tau_mat(:))) > 0)
            loss_vec(k) = Inf;
            continue
        end

        V_try = pricer( ...
            p_try, tau_mat, K, theta_mat, ...
            S0, Yb_mat, Yt_mat, N, 0); % deterministic rates
    
        V_try(isnan(V_try) | V_try < 0) = 1e-6;
    
        vol_try = blsimpv( ...
            S0, K, Yt_mat, tau_mat, V_try, ...
            'Yield', Yb_mat, 'Class', opflag_mat);
    
        vol_try = [ ...
            vol_try(:,1:mid_col_index-1), ...
            0.5*(vol_try(:,mid_col_index)+vol_try(:,mid_col_index+1)), ...
            vol_try(:,mid_col_index+2:end) ];
    
        loss_vec(k) = sqrt(mean((vol_try(:) - vol0(:)).^2));
    
    end
    
    loss_all = reshape(loss_vec, Ngrid, Ngrid);
    [min_loss, idx] = min(loss_all(:));
    [i_star, j_star] = ind2sub(size(loss_all), idx);
    rho1_opt = rho1_vec(i_star);
    rho2_opt = rho2_vec(j_star);
    sigma1_opt = sigma_rho1_est / rho1_opt;
    sigma2_opt = sigma_rho2_est / rho2_opt;

end


if N== 1
    p_guess = [ kappa_est ...
        vbar_est ...
        sigma_opt ...
        rho_opt ...
        v0_est ];
    atmVar_guess=atmFun(theta_est, v0_est, lambda_est, tau);
    atmSkew_guess=skewFun(sigma_rho_est, tau);
end

if N== 2

    p_guess = [ kappa1_est kappa2_est...
        vbar1_est vbar2_est...
        sigma1_opt sigma2_opt ...
        rho1_opt rho2_opt...
        v01_est v02_est];
    atmVar_guess = atmDoubleFun(p_opt,tau);
    atmSkew_guess= skewDouble(p_opt_skew, tau);
end

% ---------- Output Optimal Guess ----------
fprintf('\n=== Output guess parameters (p_guess) ===\n');
fprintf('p_guess = [\n');

fprintf('    %9.6f', p_guess(1:N));        fprintf('   ... %% kappa\n');
fprintf('    %9.6f', p_guess(N+1:2*N));    fprintf('   ... %% vbar\n');
fprintf('    %9.6f', p_guess(2*N+1:3*N));  fprintf('   ... %% sigma\n');
fprintf('    %9.6f', p_guess(3*N+1:4*N));  fprintf('   ... %% rho\n');
fprintf('    %9.6f', p_guess(4*N+1:5*N));  fprintf('   ... %% v0\n');


%% Plot
% Commented out so that the cpu_time below measures only the grid
% search / fit, not figure generation (see paper review, timing point).

% if N==1
%     figure; hold on; grid on;
%     plot(tau, atmVar, 'ko', 'MarkerSize', 6, 'LineWidth', 1);
%     plot(tau, atmVar_guess, 'r--o', 'LineWidth', 1);
%     xlabel('Maturity \tau');
%     ylabel('ATM Variance');
%     title('ATM Variance Fit — Heston Model');
%     legend('Observed ATM Variance', 'Fitted Curve', 'Location', 'northwest');
%     % Plot skew
%     figure; hold on; grid on;
%     plot(tau, skewVar, 'ko','MarkerSize',6);
%     plot(tau, atmSkew_guess, ...
%         'b--o', 'LineWidth',1);
%     xlabel('Maturity \tau');
%     ylabel('ATM Skew');
%     title('ATM Skew Fit — Heston Model');
%     legend('Observed Skew ATM Variance', 'Fitted Curve', 'Location', 'northwest');
% end
%
%
% if N== 2
%     figure; hold on; grid on;
%     plot(tau, atmVar,'r-o','MarkerSize',6,'DisplayName','ATM Observed');
%     plot(tau, atmVar_guess,'g--s','LineWidth',1)
%     xlabel('\tau'); ylabel('ATM Variance');
%     title('Double Heston ATM Fit');
%     legend('Observed ATM Variance', 'Fitted Curve', 'Location', 'northwest');
%
%     % Plot risultante
%     figure; hold on; grid on;
%     plot(tau, skewVar, 'ko','MarkerSize',6,'DisplayName','Observed Skew');
%     plot(tau, atmSkew_guess,'b--o','LineWidth',1);
%     xlabel('\tau'); ylabel('ATM Skew');
%     title('Double Heston — ATM Skew Fit');
%     legend('Observed Skew ATM Variance', 'Fitted Curve', 'Location', 'northwest');
% end
 cpu_time = toc;
 fprintf('CPU time (grid search): %.2f s\n', cpu_time);
end


