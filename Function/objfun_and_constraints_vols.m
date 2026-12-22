function [f, c, ceq] = objfun_and_constraints_vols(...
    p, tau_mat, tau_mat0, K, K0, theta_mat, S0, Yb_mat, Yb_mat0, Yt_mat, Yt_mat0, ...
    N, vol0, opflag_mat, mid_col_index, Vol_constr, n_constr_vol)

    c = 1e6 * ones(n_constr_vol,1); 
    c=c(:);
    f = 1e6;
    ceq = [];

   try
    V_model = pricer(p, tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, N);
    

    % Check for invalid prices: negative, NaN and inf
    if any(isnan(V_model(:)) | V_model(:) < 0)
        fprintf('Warning: Invalid V_model (min = %g, NaN = %d). Parameters:\n', min(V_model(:)), sum(isnan(V_model(:))));
        fprintf('p = [%s]\n', sprintf('%9.6f ', p));
        f = 1e6;
        %c = 1e6 * ones(1117,1) ; ceq = [];
        return;
    end
    vol_model = blsimpv(S0, K, Yt_mat, tau_mat, V_model, 'Yield', Yb_mat, 'Class', opflag_mat);
    vol_model = [vol_model(:,1:mid_col_index-1) ...
                 (vol_model(:,mid_col_index)+vol_model(:,mid_col_index+1))/2 ...
                  vol_model(:,mid_col_index+2:end)];
   
    
    %f_loss = sum(((vol_model(:) - vol0(:)) ./ vol0(:)).^2) / length(vol0(:)); 

    f_loss = sqrt(sum((vol_model(:) - vol0(:)).^2) / numel(vol_model));

    % Add regularization (L1 + L2)
    alpha = 1e-5;
    %ratio = 0.5; Elastic Net Reg
    ratio = 0;
    f_reg = alpha * (ratio * norm(p, 1) + (1 - ratio) * norm(p, 2)^2);
    f = f_loss + f_reg;

    % The moments E[S^alpha] used by the Fourier pricer (alpha_call, alpha_put) must be
    % finite up to the longest maturity: c_moment <= 0, see momentConstraint.m
    c_moment = momentConstraint(p, N, max(tau_mat(:)));

    if Vol_constr == 1
        
        % Constraints
            %% 0. Constraint on positive prices
            c_price = -V_model(:);
        
            %% 1. Positivity: Xi >= 0 ⇨ -Xi <= 0
            c_pos = -vol_model(:);
        
            %% 2. Durrleman Calendar Spreads:
            % (dσ/dτ) - (∂σ/∂K)(dK/dτ) + K*(r-q)*(∂σ/∂K) + σ/(2τ) ≥ 0
            % The K*(r-q)*dSigma_dK term is the carry correction: the
            % Durrleman/Gatheral-Jacquier condition holds at fixed forward
            % moneyness, not at fixed K; the two coincide only when r=q.
            % Without it this constraint silently assumes r=q=0 (as does
            % its source, Durrleman 2010, which states this explicitly).
            dSigma_dtau = diff(vol_model, 1, 1) ./ diff(tau_mat0, 1, 1);
            dSigma_dK   = diff(vol_model, 1, 2) ./ diff(K0, 1, 2);
            dK_dtau     = diff(K0, 1, 1) ./ diff(tau_mat0, 1, 1);

            % Forward (instantaneous) rates between adjacent tenors: every
            % condition below that discretises a maturity derivative needs
            % the forward rate at fixed forward moneyness, not the zero
            % yields r_j,q_j (exact only for a flat curve, with an error
            % otherwise proportional to the curve's slope, not to the
            % discretisation step). Vertical/butterfly/tail conditions
            % (fixed maturity) keep the zero yields r_j,q_j unchanged.
            tau_col0  = tau_mat0(:,1);
            r_bar_col = (Yt_mat0(2:end,1).*tau_col0(2:end) - Yt_mat0(1:end-1,1).*tau_col0(1:end-1)) ...
                ./ (tau_col0(2:end) - tau_col0(1:end-1));
            q_bar_col = (Yb_mat0(2:end,1).*tau_col0(2:end) - Yb_mat0(1:end-1,1).*tau_col0(1:end-1)) ...
                ./ (tau_col0(2:end) - tau_col0(1:end-1));
            r_bar_mat0 = repmat(r_bar_col, 1, size(Yt_mat0,2));
            q_bar_mat0 = repmat(q_bar_col, 1, size(Yb_mat0,2));

            % --- Calendar spread on sigma, commented out; Test ---
            % carry_corr_monotonicity = K0(1:end-1,1:end-1) ...
            % .* (r_bar_mat0(:,1:end-1) - q_bar_mat0(:,1:end-1)) ...
            % .* dSigma_dK(1:end-1,:);
            %
            % c_monotonicity = -(dSigma_dtau(:,1:end-1) ...
            % - dSigma_dK(1:end-1,:) .* dK_dtau(:,1:end-1) ...
            % + carry_corr_monotonicity ...
            % + vol_model(1:end-1,1:end-1) ./ (2 .* tau_mat0(1:end-1,1:end-1)));
            %
            % c_monotonicity = c_monotonicity(:);

            % --- Calendar spread on total variance w, direct slope (active; Test) ---
            % Carry and strike-drift correction applied to w directly, using
            % the direct forward-difference slope of w itself across
            % strikes at maturity tau_j (no chain rule through sigma).
            dK_raw   = diff(K0, 1, 1);         % K_{i,j+1}-K_{i,j}
            dtau_raw = diff(tau_mat0, 1, 1);   % tau_{j+1}-tau_j

            Kshift = dK_raw(:,1:end-1) ...
                - K0(1:end-1,1:end-1) .* (r_bar_mat0(:,1:end-1) - q_bar_mat0(:,1:end-1)) .* dtau_raw(:,1:end-1);

            w_full = vol_model.^2 .* tau_mat0;              % w_{i,j} on the full grid
            dW_dK  = diff(w_full, 1, 2) ./ diff(K0, 1, 2);  % direct slope of w across strikes

            w_slope = dW_dK(1:end-1,:);                     % slope at maturity tau_j

            w_ij  = vol_model(1:end-1,1:end-1).^2 .* tau_mat0(1:end-1,1:end-1);
            w_ij1 = vol_model(2:end,1:end-1).^2   .* tau_mat0(2:end,1:end-1);
            w_adj = w_ij1 - w_slope .* Kshift;

            c_monotonicity = -(w_adj - w_ij);
            c_monotonicity = c_monotonicity(:);
        
        
        
            %% 3. Durrleman Vertical Spreads:
            d1_mat = ( log(S0 ./ K0) + (Yt_mat0 - Yb_mat0 + 0.5 .* vol_model.^2) .* tau_mat0 ) ./ (vol_model .* sqrt(tau_mat0));
            d2_mat = d1_mat - vol_model.* sqrt(tau_mat0);
           
            term_d1 = normcdf(-d1_mat(:,1:end-1)) ./ (normpdf(d1_mat(:,1:end-1)) .* sqrt(tau_mat0(:,1:end-1))); % Φ(-d1)/(φ(d1)√τ)
            term_d2 = normcdf(d2_mat(:,1:end-1))  ./ (normpdf(d2_mat(:,1:end-1)) .* sqrt(tau_mat0(:,1:end-1))); % Φ(d2)/(φ(d2) √τ)
        
            % Lower bound: 0 <= K_i * dσ/dK + Φ(-d1)/(φ(d1) √τ
            c_lower = -(K0(:,1:end-1) .* dSigma_dK + term_d1);  
            % Upper bound: K_i * dσ/dK - Φ(d2)/(φ(d2) √τ) <= 0
            c_upper =  K0(:,1:end-1) .* dSigma_dK - term_d2;
    
            % Compute backward difference for the last strike column
            dSigma_dK_last = (vol_model(:,end) - vol_model(:,end-1)) ./ (K0(:,end) - K0(:,end-1));
            d1_last = ( log(S0 ./ K0(:,end)) + (Yt_mat0(:,end) - Yb_mat0(:,end) + 0.5 .* vol_model(:,end).^2) .* tau_mat0(:,end) ) ...
                      ./ (vol_model(:,end) .* sqrt(tau_mat0(:,end)));
            d2_last = d1_last - vol_model(:,end) .* sqrt(tau_mat0(:,end));
            
            term_d1_last = normcdf(-d1_last) ./ (normpdf(d1_last) .* sqrt(tau_mat0(:,end)));
            term_d2_last = normcdf(d2_last)  ./ (normpdf(d2_last) .* sqrt(tau_mat0(:,end)));
            c_lower_last = -(K0(:,end) .* dSigma_dK_last + term_d1_last);
            c_upper_last =  K0(:,end) .* dSigma_dK_last - term_d2_last;
            
            c_vertical = [c_lower(:); c_upper(:); c_lower_last(:); c_upper_last(:)];
            
    
    
    
            %% 4. Durrleman Butterfly Spreads:
        
            % Central difference along strike (second derivative, non-uniform strike grid)
            d2Sigma_dK2 = 2 .* (dSigma_dK(:,2:end) - dSigma_dK(:,1:end-1)) ...
                       ./ (K0(:,3:end) - K0(:,1:end-2));
            % --- Term 1: squared term
            %term1 = (1 - log(K0(:,2:end-1)./S0) ./ vol_model(:,2:end-1) .* K0(:,2:end-1) .* dSigma_dK(:,2:end)).^2;
            term1 = (1 - log(K0(:,2:end-1) ./ (S0 .* exp((Yt_mat0(:,2:end-1) - Yb_mat0(:,2:end-1)) .* tau_mat0(:,2:end-1)))) ...
             ./ vol_model(:,2:end-1) .* K0(:,2:end-1) .* dSigma_dK(:,2:end)).^2;
    
            % --- Term 2: negative quadratic term
            term2 = -0.25 .* tau_mat0(:,2:end-1).^2 .* vol_model(:,2:end-1).^2 .* (K0(:,2:end-1) .* dSigma_dK(:,2:end)).^2;
            % --- Term 3: linear term with second derivative
            term3 = tau_mat0(:,2:end-1) .* vol_model(:,2:end-1) .* (K0(:,2:end-1) .* dSigma_dK(:,2:end) + K0(:,2:end-1).^2 .* d2Sigma_dK2);
            % --- Combine terms for Durrleman constraint
            c_durr = term1 + term2 + term3;
            % --- Negative for fmincon (0 <= constraint)
            c_durr = -c_durr(:);
        
            %% 5. Dupire condition: (commented out; Test)

            % F_mat0 = S0 .* exp( (Yt_mat0 - Yb_mat0) .* tau_mat0 );
            % F_tau = F_mat0(1:end-1, 2:end-1);
            %
            % logKF = log(K0(1:end-1, 2:end-1) ./ F_tau);
            %
            % % ---- A term ----
            % % Same carry correction as the calendar spread (Section 2 above):
            % % A = dw/dtau at FIXED k (Gatheral-Jacquier), not at fixed K;
            % % the (rbar-qbar)*dSigma_dK term restores this when rbar~=qbar.
            % carry_corr_A = K0(1:end-1,2:end-1) ...
            %     .* (r_bar_mat0(:,2:end-1) - q_bar_mat0(:,2:end-1)) ...
            %     .* dSigma_dK(1:end-1,2:end);
            % A = vol_model(1:end-1, 2:end-1) .* ( 2 .* tau_mat0(1:end-1, 2:end-1) .* ( dSigma_dtau(:,2:end-1) - dSigma_dK(1:end-1,2:end).*dK_dtau(:,2:end-1) + carry_corr_A ) + vol_model(1:end-1, 2:end-1) );
            % % ---- B term ---
            % B1 = - 2 .* K0(1:end-1, 2:end-1) ...
            %       .* (logKF ./ vol_model(1:end-1, 2:end-1)) ...
            %       .* dSigma_dK(1:end-1,2:end);
            %
            % B2 = (K0(1:end-1, 2:end-1) .* tau_mat0(1:end-1, 2:end-1) .* vol_model(1:end-1, 2:end-1)).^2 ...
            %   .* (dSigma_dK(1:end-1,2:end)).^2 ...
            %   .* (-1/4 - 1 ./ (vol_model(1:end-1,2:end-1).^2 .* tau_mat0(1:end-1,2:end-1)) ...
            %       + (logKF.^2) ./ (vol_model(1:end-1,2:end-1).^4 .* tau_mat0(1:end-1,2:end-1).^2));
            %
            %
            % B3 = tau_mat0(1:end-1, 2:end-1) .* K0(1:end-1, 2:end-1).^2 ...
            %       .* ( (vol_model(1:end-1, 2:end-1) ./ K0(1:end-1, 2:end-1)) .* dSigma_dK(1:end-1,2:end) ...
            %           + (dSigma_dK(1:end-1,2:end)).^2 ...
            %           + vol_model(1:end-1, 2:end-1) .* d2Sigma_dK2(1:end-1,:) );
            %
            % B = 1 + B1 + B2 + B3;
            % c_dupire = -(A ./ B);
            % c_dupire = c_dupire(:);

            %Tails condition, commented out; Test
            % c_tail_call = vol_model(:,end) - sqrt(2 .* log(K0(:,end) ./ ( ...
                % S0 .* exp( (Yt_mat0(:,end) - Yb_mat0(:,end)) .* tau_mat0(:,end) )) ) ./ tau_mat0(:,end));
            %
            % c_tail_put = vol_model(:,1) - sqrt( 2 .* abs(log( K0(:,1) ./ ( S0 .* exp( (Yt_mat0(:,1) - ...
                % Yb_mat0(:,1)) .* tau_mat0(:,1) ) ) )) ./ tau_mat0(:,1) );




        % Combined constraints
        c = [c_price; ...
            c_pos;  ...
            c_monotonicity;...
            c_vertical; ...
            c_durr;...
            %c_dupire; ...
            %c_tail_call(:);...
            %c_tail_put(:);...
            c_moment(:)];
         %disp(max(c))

        if any(isnan(c) | isinf(c))
            warning('Constraint with NaN or Inf');
            c = 1e6 * ones(n_constr_vol,1); 
            c=c(:);
           
        end
    else

        c = c_moment(:);
        %disp(max(c))
    end

      catch

    end
end

