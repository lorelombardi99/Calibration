%% Optimisation setup
if save_iter_info==1
    fmincon_history_step1 = []; 
    fmincon_history_step2 = [];
    opts_price = optimoptions('fmincon', 'Algorithm', Price_Algorithm,'Display', 'iter', ...
    'UseParallel', useParallel, 'ConstraintTolerance', Price_ConstraintTol, 'MaxFunctionEvaluations', Price_MaxFunEvals, ...
    'OptimalityTolerance', Price_OptimalityTol, 'StepTolerance', Price_StepTol, ...
    'MaxIterations', Price_MaxIterations*price_cal,'FiniteDifferenceType','central','FiniteDifferenceStepSize', 1e-6,  'ScaleProblem', 'obj-and-constr', OutputFcn=@saveIterStep1, ObjectiveLimit=Price_ObjectiveLimit);

    opts_vol = optimoptions('fmincon', 'Algorithm', Vol_Algorithm,'Display', 'iter', ...
    'UseParallel', useParallel, 'ConstraintTolerance', Vol_ConstraintTol, 'MaxFunctionEvaluations', Vol_MaxFunEvals, ...
    'OptimalityTolerance', Vol_OptimalityTol, 'StepTolerance', Vol_StepTol, ...
    'MaxIterations',Vol_MaxIterations*vol_cal ,'FiniteDifferenceType','central','FiniteDifferenceStepSize', 1e-6, 'ScaleProblem', 'obj-and-constr', OutputFcn=@saveIterStep2, ObjectiveLimit=Vol_ObjectiveLimit );
else 
    opts_price = optimoptions('fmincon', 'Algorithm', Price_Algorithm, 'Display', 'iter', ...
    'UseParallel', useParallel, 'ConstraintTolerance', Price_ConstraintTol, 'MaxFunctionEvaluations', Price_MaxFunEvals, ...
    'OptimalityTolerance', Price_OptimalityTol, 'StepTolerance', Price_StepTol, ...
    'MaxIterations', Price_MaxIterations*price_cal, 'FiniteDifferenceType','central','FiniteDifferenceStepSize', 1e-6,'ScaleProblem', 'obj-and-constr', ObjectiveLimit=Price_ObjectiveLimit);

    opts_vol = optimoptions('fmincon', 'Algorithm', Vol_Algorithm, 'Display', 'iter', ...
    'UseParallel', useParallel, 'ConstraintTolerance', Vol_ConstraintTol, 'MaxFunctionEvaluations', Vol_MaxFunEvals, ...
    'OptimalityTolerance', Vol_OptimalityTol, 'StepTolerance', Vol_StepTol, ...
    'MaxIterations',Vol_MaxIterations*vol_cal ,'FiniteDifferenceType','central','FiniteDifferenceStepSize', 1e-6, 'ScaleProblem', 'obj-and-constr', ObjectiveLimit=Vol_ObjectiveLimit);
end

%% Initial Guess 
[p0 ,atmVar_guess ,atmSkew_guess] = InitialGuess(vol0,S0, Yt_mat0, Yb_mat0, tau_mat0, K0, Yt_mat, Yb_mat,opflag_mat, tau_mat,theta_mat,mid_col_index, K, N);

Vp = pricer(p0,tau_mat,K,-1*ones(size(K)),S0,Yb_mat,Yt_mat,N);
Vc = pricer(p0,tau_mat,K,   ones(size(K)),S0,Yb_mat,Yt_mat,N);
pc_check = Vp + S0*exp(-Yb_mat.*tau_mat) - Vc - K.*exp(-Yt_mat.*tau_mat);

% Moment constraints of the pricer (momentConstraint.m): 2*N for damping exponents
% outside [0,1] (e.g. alpha = [3/2 -1/2]), none for alpha in [0,1] (e.g. 1/2)
n_constr_moment = numel(momentConstraint(p0, N, max(tau_mat(:))));

if Vol_constr==1
    Nt = size(tau_mat, 1);  % number of maturities
    Nk = size(K, 2);        % number of strikes
   n_constr_vol =( Nt*Nk + ...                  % non neg price
    Nt*(Nk-1) + ...              % non neg price
    (Nt-1)*(Nk-2) + ...          % calendar
    Nt*(Nk-1)*2 + ...            % vertical
    Nt*(Nk-3)+  ...              % durrl
   ... (Nt-1)*(Nk-3)+... % dupire, commented out; Test
   ... (Nt*2)+... % tails, commented out; Test
  + n_constr_moment); % moments of the pricer finite up to tmax

else
    n_constr_vol = n_constr_moment; % moments of the pricer finite up to tmax
end

%% Parameter optimisation

CPUtimes = zeros(1,1);

% Allocate arrays
numParams = 5*N;

%% Parameter search boundaries
p_min = zeros(numParams,1);
p_max = zeros(numParams,1);

% kappa
p_min(1:N) = 0;
p_max(1:N) = 5;

% vbar (v_infinity)
p_min(N+1:2*N) = 0;
p_max(N+1:2*N) = max(vol(:).^2);

% sigma
p_min(2*N+1:3*N) = 0.005;
p_max(2*N+1:3*N) = 1;

% rho
p_min(3*N+1:4*N) = -1;
p_max(3*N+1:4*N) = 1;

% v0
p_min(4*N+1:5*N) = 0;
p_max(4*N+1:5*N) = max(vol(:).^2);

p0 = p0(:);
p_min = p_min(:);
p_max = p_max(:);

% Activate Parallel pool 
if useParallel && isempty(gcp('nocreate'))
    parpool('local');
    fprintf('Parallel pool started successfully.\n');
end

tic
%% Price Calibration 
if price_cal==1 && vol_cal==0
    if Price_constr == 1
        fprintf('\n Optimization on prices - With constraints\n');
    else
        fprintf('\n Optimization on prices - Without constraints\n');
    end

    % Main function computing both objective and constraints
    % Create cached function handles
    [f_prices, nonlcon_prices_func] = make_cached_objcon_price(tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, N, V, vega, Price_constr);
    [p_opt, error_price, exitflag_price, output_price] = fmincon(...
        f_prices, p0, [], [], [], [], p_min, p_max, nonlcon_prices_func, opts_price);
    CPUtime = toc;
end

%% Volatility calibration
if price_cal==0 && vol_cal==1
    if Vol_constr == 1
        fprintf('\n Optimization on volatilities - With constraints\n');
    else
        fprintf('\nStep Optimization on volatilities - Without constraints\n');
    end

    % Main function computing both objective and constraints
    % Create cached function handles
    [f_vols, nonlcon_vols_func] = make_cached_objcon_vol(tau_mat, tau_mat0, K, K0, theta_mat, S0, ...
        Yb_mat, Yb_mat0, Yt_mat, Yt_mat0, ...
        N, vol0, opflag_mat, mid_col_index, Vol_constr, n_constr_vol);
    % Run fmincon with cached evaluation
    [p_opt, error_vol, exitflag_vol, output_vol] = fmincon(...
        f_vols, p0, [], [], [], [], p_min, p_max, nonlcon_vols_func, opts_vol);
    CPUtime = toc;
end

%% 2 Step Calibration
if price_cal==1 && vol_cal==1
    % Step 1: Optimize on prices
    if Price_constr == 1
        fprintf('\nStep 1: Optimization on prices - With constraints\n');
    else
        fprintf('\nStep 1: Optimization on prices - Without constraints\n');
    end

    % Main function computing both objective and constraints
    % Create cached function handles
    [f_prices, nonlcon_prices_func] = make_cached_objcon_price(tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, N, V, vega, Price_constr);

    % Run fmincon
    [p_step1, error_step1, exitflag_step1, output_step1] = fmincon(...
        f_prices, p0, [], [], [], [], p_min, p_max, nonlcon_prices_func, opts_price);

    % Step 2: Optimize on volatilities
    if Vol_constr == 1
        fprintf('\nStep 2: Optimization on volatilities - With constraints\n');
    else
        fprintf('\nStep 2: Optimization on volatilities - Without constraints\n');
    end

    % Main function computing both objective and constraints
    % Create cached function handles
    [f_vols, nonlcon_vols_func] = make_cached_objcon_vol(tau_mat, tau_mat0, K, K0, theta_mat, S0, ...
        Yb_mat, Yb_mat0, Yt_mat, Yt_mat0, ...
        N, vol0, opflag_mat, mid_col_index,Vol_constr, n_constr_vol);

    % Run fmincon with cached evaluation
    [p_opt, error_step2, exitflag_step2, output_step2] = fmincon(...
        f_vols, p_step1, [], [], [], [], p_min, p_max, nonlcon_vols_func, opts_vol);

    CPUtime = toc;

    % ---------- Output Step 1 ----------
    fprintf('\n=== Output 1st step (p\\_step1) ===\n');
    fprintf('p_step1 = [\n');

    fprintf(' %9.6f', p_step1(1:N));      fprintf(' ... %% kappa\n         ');
    fprintf(' %9.6f', p_step1(N+1:2*N));  fprintf(' ... %% vbar\n         ');
    fprintf(' %9.6f', p_step1(2*N+1:3*N));fprintf(' ... %% sigma\n         ');
    fprintf(' %9.6f', p_step1(3*N+1:4*N));fprintf(' ... %% rho\n         ');
    fprintf(' %9.6f', p_step1(4*N+1:5*N));fprintf(' ... %% v0\n         ');

    %% Error
    % Calculate pure errors Step 1
    V_model_step1 = pricer(p_step1, tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, N);
    vol_model_step1 = blsimpv(S0, K, Yt_mat, tau_mat, V_model_step1, 'Yield', Yb_mat, 'Class', opflag_mat);
    vol_model_step1 = [ vol_model_step1(:,1:mid_col_index-1) ...
                         ( vol_model_step1(:,mid_col_index)+ vol_model_step1(:,mid_col_index+1))/2 ...
                           vol_model_step1(:,mid_col_index+2:end)];

    %% --- STEP 1 ERRORS ---
    % Prices
    error_prices_step1 = sqrt(sum(((V_model_step1(:) - V(:)).^2) ./ (vega(:).^2)) / numel(V_model_step1));
    error_prices_mae_step1 = mean(abs(V_model_step1(:) - V(:)));
    error_prices_mape_step1 = mean(abs((V_model_step1(:) - V(:)) ./ V(:))) * 100;

    % Volatilities
    error_vols_step1 = sqrt(sum((vol_model_step1(:) - vol0(:)).^2) / numel(vol_model_step1));
    error_vols_mae_step1 = mean(abs(vol_model_step1(:) - vol0(:)));
    error_vols_mape_step1 = mean(abs((vol_model_step1(:) - vol0(:)) ./ vol0(:))) * 100;
end

% ---------- Output Optimal ----------
fprintf('\n=== Output optimal parameters (p_opt) ===\n');
fprintf('p_opt = [\n');

fprintf('    %9.6f', p_opt(1:N));        fprintf('   ... %% kappa\n');
fprintf('    %9.6f', p_opt(N+1:2*N));    fprintf('   ... %% vbar\n');
fprintf('    %9.6f', p_opt(2*N+1:3*N));  fprintf('   ... %% sigma\n');
fprintf('    %9.6f', p_opt(3*N+1:4*N));  fprintf('   ... %% rho\n');
fprintf('    %9.6f', p_opt(4*N+1:5*N));  fprintf('   ... %% v0\n');

%% Monitoring of the Feller ratio = beta
if N==1
    beta_end = p_opt(1)*p_opt(2)./p_opt(3).^2;
    fprintf('Final beta (kappa.*vbar./sigma.^2) = %9.6f\n', beta_end);
elseif N==2
    beta1_end = p_opt(1)*p_opt(3)./p_opt(5).^2;
    beta2_end = p_opt(2)*p_opt(4)./p_opt(6).^2;
    fprintf('Final beta_1 (kappa1.*vbar1./sigma1.^2) = %9.6f\n', beta1_end);
    fprintf('Final beta_2 (kappa2.*vbar2./sigma2.^2) = %9.6f\n', beta2_end);
end

%% Error 
V_model = pricer(p_opt, tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, N);
vol_model = blsimpv(S0, K, Yt_mat, tau_mat, V_model, 'Yield', Yb_mat, 'Class', opflag_mat);
vol_model = [ vol_model(:,1:mid_col_index-1) ...
                     ( vol_model(:,mid_col_index)+ vol_model(:,mid_col_index+1))/2 ...
                       vol_model(:,mid_col_index+2:end)];

%% --- STEP 2 ERRORS ---
% Prices
error_prices = sqrt(sum(((V_model(:) - V(:)).^2) ./ (vega(:).^2)) / numel(V_model));
error_prices_mae = mean(abs(V_model(:) - V(:)));
error_prices_mape = mean(abs((V_model(:) - V(:)) ./ V(:))) * 100;

% Volatilities
error_vols = sqrt(sum((vol_model(:) - vol0(:)).^2) / numel(vol_model));
error_vols_mae = mean(abs(vol_model(:) - vol0(:)));
error_vols_mape = mean(abs((vol_model(:) - vol0(:)) ./ vol0(:))) * 100;

%----------- Error Stats ------
if price_cal==1 && vol_cal==1
    fprintf('--- STEP 1 ERRORS ---\n');
    fprintf('Price RMSE (normalized by vega): %.8f\n', error_prices_step1);
    fprintf('Price MAE: %.8f\n', error_prices_mae_step1);
    fprintf('Price MAPE: %.5f%%\n', error_prices_mape_step1);
    fprintf('Volatility RMSE: %.8f\n', error_vols_step1);
    fprintf('Volatility MAE: %.8f\n', error_vols_mae_step1);
    fprintf('Volatility MAPE: %.5f%%\n', error_vols_mape_step1);
end

fprintf('--- STEP 2 ERRORS ---\n');
fprintf('Price RMSE (normalized by vega): %.8f\n', error_prices);
fprintf('Price MAE: %.8f\n', error_prices_mae);
fprintf('Price MAPE: %.5f%%\n', error_prices_mape);
fprintf('Volatility RMSE: %.8f\n', error_vols);
fprintf('Volatility MAE: %.8f\n', error_vols_mae);
fprintf('Volatility MAPE: %.5f%%\n', error_vols_mape);

if save_iter_info == 1
    if N == 1
        param_names = {'iter','funccount','fval','feas','stepsize','norm_step','firstorderopt', ...
            'kappa','vbar','sigma','rho','v0'};
    end

    if N==2
        param_names = {'iter','funccount','fval','feas','stepsize','norm_step','firstorderopt', ...
            'kappa1','kappa2','vbar1','vbar2','sigma1','sigma2','rho1','rho2', ...
            'v0_1','v0_2'};
    end

    if price_cal==1
        T1 = array2table(fmincon_history_step1, 'VariableNames', param_names);
        param_cols = 8:width(T1);
        param_names_only = T1.Properties.VariableNames(param_cols);
        num_params = length(param_cols);
        N_it_price=table2array(T1(end, "iter"));
        N_funCount_price=table2array(T1(end, "funccount"));
        fprintf('CPUtime/iter: %.8f\n', CPUtime/N_it_price);
        fprintf('CPUtime/func: %.8f\n', CPUtime/N_funCount_price);
    end

    if vol_cal==1
        T2 = array2table(fmincon_history_step2, 'VariableNames', param_names);
        param_cols = 8:width(T2);
        param_names_only = T2.Properties.VariableNames(param_cols);
        num_params = length(param_cols);
        N_it_vol=table2array(T2(end, "iter"));
        N_funCount_vol=table2array(T2(end, "funccount"));
        fprintf('CPUtime/iter: %.8f\n', CPUtime/N_it_vol);
        fprintf('CPUtime/func: %.8f\n', CPUtime/N_funCount_vol);
    end
end

%% Time result
fprintf('--- Time results ---\n');
fprintf('CPUtime: %.8f\n', CPUtime);
if save_iter_info == 1
    if price_cal==1
        N_it_price=table2array(T1(end, "iter"));
        N_funCount_price=table2array(T1(end, "funccount"));
        fprintf('CPUtime/iter: %.8f\n', CPUtime/N_it_price);
        fprintf('CPUtime/func: %.8f\n', CPUtime/N_funCount_price);
    end

    if vol_cal==1
        N_it_vol=table2array(T2(end, "iter"));
        N_funCount_vol=table2array(T2(end, "funccount"));
        fprintf('CPUtime/iter: %.8f\n', CPUtime/N_it_vol);
        fprintf('CPUtime/func: %.8f\n', CPUtime/N_funCount_vol);
    end
end

