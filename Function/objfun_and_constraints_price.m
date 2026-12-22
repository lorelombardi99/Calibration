function [f, c, ceq] = objfun_and_constraints_price(p, tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, N, V, vega, Price_constr)

        %% Price
        V_model = pricer(p, tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, N);
    
        %% Obj 
        %f_loss = sum(abs(V_model(:) - V(:)) ./ abs(V(:))) / numel(V);
        %f_loss = sum(((V_model(:) - V(:)).^2) ./ (vega(:).^2)) / numel(V);
        f_loss = sqrt(sum(((V_model(:) - V(:)).^2) ./ (vega(:).^2)) /numel(V_model)); 
        %f_loss= sqrt( sum( ((V_model(:) - V(:)) ./ V(:)).^2 ) / numel(V_model) );
        alpha = 1e-5;
        %ratio = 0.5; % Elastic
        ratio = 0; % Tikhonov
        f_EN = f_loss + alpha * (ratio * norm(p, 1) + (1 - ratio) * norm(p, 2)^2);
        f = f_EN;
        % The moments E[S^alpha] used by the Fourier pricer (alpha_call, alpha_put) must be
        % finite up to the longest maturity: c_moment <= 0, see momentConstraint.m
        c_moment = momentConstraint(p, N, max(tau_mat(:)));

        %% 1. Positivity constraint
        if Price_constr == 1
            cV = -V_model(:); % V >= 0 <=> -V <= 0
         
            % --- Split call and put ---
            V_call = V_model(:, theta_mat(1,:) == +1);
            V_put  = V_model(:, theta_mat(1,:) == -1);
            K_call = K(:, theta_mat(1,:) == +1);
            K_put  = K(:, theta_mat(1,:) == -1);
            
    
            
            %% 2. Calendar Spread
            % Forward (instantaneous) rates between adjacent tenors: the
            % continuous calendar-spread condition needs the forward rate
            % at fixed forward moneyness, (dK/dtau)_MF = K*(f_r-f_q), not
            % the zero yields r_j,q_j (exact only for a flat curve, with
            % an error otherwise proportional to the curve's slope, not
            % to the discretisation step). Used only where a maturity
            % derivative is discretised; vertical/butterfly/tail
            % conditions (fixed maturity) keep the zero yields r_j,q_j.
            tau_col = tau_mat(:,1);
            r_bar = (Yt_mat(2:end,1).*tau_col(2:end) - Yt_mat(1:end-1,1).*tau_col(1:end-1)) ...
                ./ (tau_col(2:end) - tau_col(1:end-1));
            q_bar = (Yb_mat(2:end,1).*tau_col(2:end) - Yb_mat(1:end-1,1).*tau_col(1:end-1)) ...
                ./ (tau_col(2:end) - tau_col(1:end-1));

            % === CALL ===
            % differences across maturities and strikes
            dVtau_call = diff(V_call, 1, 1);
            dVK_call   = diff(V_call, 1, 2);
            dK_call    = diff(K_call, 1, 2);
            % slope
            slope_call = dVK_call ./ dK_call;
            % Carry correction (martingale argument, valid for r~=q):
            % q*V + K*(r-q)*dV/dK must be added, scaled by dtau to match
            % the un-normalized scale of the grid-correction term above.
            dtau_call_rep = repmat(diff(tau_mat(:,1),1,1), 1, size(slope_call,2));
            q_call_rep    = repmat(q_bar, 1, size(slope_call,2));
            r_call_rep    = repmat(r_bar, 1, size(slope_call,2));
            carry_corr_call = dtau_call_rep .* ( ...
                q_call_rep .* V_call(1:end-1,1:end-1) ...
                + K_call(1:end-1,1:end-1) .* (r_call_rep - q_call_rep) .* slope_call(1:end-1,:) );
            % Calendar Spread Call
            ctau_call = -( dVtau_call(:,1:end-1) ...
                - slope_call(1:end-1,:) .* (K_call(2:end,1:end-1) - K_call(1:end-1,1:end-1)) ...
                + carry_corr_call );
            ctau_call = ctau_call(:);
            
            % === PUT === % differences across maturities and strikes
            dVtau_put = diff(V_put, 1, 1);
            dVK_put   = diff(V_put, 1, 2);
            dK_put    = diff(K_put, 1, 2);
            % slope 
            slope_put = dVK_put ./ dK_put;
            % Discount factor (still needed below, for the Vertical Spread)
            disc_r = exp(-Yt_mat(:,1).*tau_mat(:,1));
            disc_q = exp(-Yb_mat(:,1).*tau_mat(:,1));

            % Carry correction (same martingale argument as for the call,
            % gives the identical form q*V + K*(r-q)*dV/dK, scaled by dtau).
            % The calendar-spread condition has the IDENTICAL form for
            % calls and puts: substituting put-call parity (V_put = V_call
            % - S0*e^{-q*tau} + K*e^{-r*tau}) into the call's condition,
            % every discount-factor cross-term cancels exactly (verified
            % symbolically) -- no extra disc_r/disc_q terms are needed or
            % correct. The previous version of this block carried such
            % terms and produced false-positive violations at long
            % maturities whenever r,q are not (nearly) flat across tenors.
            dtau_put_rep = repmat(diff(tau_mat(:,1),1,1), 1, size(slope_put,2));
            q_put_rep    = repmat(q_bar, 1, size(slope_put,2));
            r_put_rep    = repmat(r_bar, 1, size(slope_put,2));
            carry_corr_put = dtau_put_rep .* ( ...
                q_put_rep .* V_put(1:end-1,1:end-1) ...
                + K_put(1:end-1,1:end-1) .* (r_put_rep - q_put_rep) .* slope_put(1:end-1,:) );

            % Calendar Spread Put
            ctau_put = -( dVtau_put(:,1:end-1) ...
                - slope_put(1:end-1,:) .* (K_put(2:end,1:end-1) - K_put(1:end-1,1:end-1)) ...
                + carry_corr_put );
            ctau_put = ctau_put(:);
        
        
            %% 3. Vertical Spread
            % Slope Call
            disc_r_rep = repmat(disc_r, 1, size(slope_call,2)); 
            % slope_call >= -exp(-r_j tau_j)  -->  -slope_call - disc_r_rep <= 0
            c_lower_call = -(slope_call + disc_r_rep);
            % slope_call <= 0  -->  slope_call <= 0
            c_upper_call = slope_call;
           
            slope_last = (V_call(:,end) - V_call(:,end-1)) ./ (K_call(:,end) - K_call(:,end-1));
            c_lower_last = -slope_last - disc_r;  % slope >= -exp(-r*tau)
            c_upper_last =  slope_last;
        
            c_slope_call_full = [c_lower_call(:); c_upper_call(:);...
                c_lower_last(:); c_upper_last(:)
                ];
        
            % Slope Put
            disc_r_put_rep = repmat(disc_r, 1, size(slope_put,2));
            
            % slope_put >= 0  -->  -slope_put <= 0
            c_lower_put = -slope_put;
            %  slope_put <= e^{-r tau}  -->  slope_put - disc_r_put <= 0
            c_upper_put = slope_put - disc_r_put_rep;
            slope_put_last = (V_put(:,end) - V_put(:,end-1)) ./ (K_put(:,end) - K_put(:,end-1));
            c_lower_put_last = -slope_put_last;
            c_upper_put_last = slope_put_last - disc_r;
    
            c_slope_put_full = [c_lower_put(:); c_upper_put(:)...
                ;c_lower_put_last(:); c_upper_put_last(:)];
        
            %% 4. Butterfly spread
    
            % Call options
            % convexity call: slope_{i} - slope_{i-1} >= 0  -->  - (slope_i - slope_{i-1}) <= 0
            cK2_call = -( slope_call(:,2:end) - slope_call(:,1:end-1) );
            cK2_call = cK2_call(:);
            % Put options
            % convexity put: slope_{i} - slope_{i-1} >= 0  -->  - (slope_i - slope_{i-1}) <= 0
            cK2_put = -( slope_put(:,2:end) - slope_put(:,1:end-1) );
            cK2_put = cK2_put(:);
        
            %% 5. Dupire constraint (commented out; Test)
            % % Call
            % dVtau_call = diff(V_call,1,1);
            % dtau_call  = diff(tau_mat(:,1));
            % dtau_call_rep = repmat(dtau_call,1,size(V_call,2)-1);
            %
            % % First derivative with respect to strike (slope)
            % dVK_call   = diff(V_call,1,2);
            % dK_call    = diff(K_call,1,2);
            % slope_call = dVK_call ./ dK_call;        % ∂V/∂K
            %
            % % Second derivative with respect to strike (central difference, non-uniform grid)
            % d2V_dK2 = 2 .* (slope_call(:,2:end) - slope_call(:,1:end-1)) ...
            %            ./ (K_call(:,3:end) - K_call(:,1:end-2));
            %
            % cols = 2:size(V_call,2)-1;
            %
            % % Dupire numerator with derivative correction
            % % (uses r_bar,q_bar, not the zero yields: this term has a
            % % maturity derivative, same as the calendar spread above)
            % num_call = dVtau_call(:,cols) ./ dtau_call_rep(:,cols-1) ...
            %          + ((r_bar - q_bar) .* K_call(1:end-1,cols) ...
            %          - (K_call(2:end,cols) - K_call(1:end-1,cols)) ./ dtau_call_rep(:,cols-1)) ...
            %          .* slope_call(1:end-1,cols) ...
            %          + q_bar .* V_call(1:end-1,cols);
            % % Dupire denominator
            % denom_call = 0.5 * (K_call(1:end-1,cols).^2) .* d2V_dK2(1:end-1,:);
            % c_sigma_call = -num_call ./ denom_call;
            % c_sigma_call = c_sigma_call(:);
            %
            % %% === Dupire constraint PUT
            % dVtau_put = diff(V_put,1,1);
            % dtau_put  = diff(tau_mat(:,1));
            % dtau_put_rep = repmat(dtau_put,1,size(V_put,2)-1);
            %
            % % First derivative with respect to strike (slope)
            % dVK_put   = diff(V_put,1,2);
            % dK_put    = diff(K_put,1,2);
            % slope_put = dVK_put ./ dK_put;
            %
            % % Second derivative with respect to strike (central difference, non-uniform grid)
            % d2V_dK2_put = 2 .* (slope_put(:,2:end) - slope_put(:,1:end-1)) ...
            %                ./ (K_put(:,3:end) - K_put(:,1:end-2));
            %
            % cols_put = 2:size(V_put,2)-1;
            %
            % % Dupire numerator with derivative correction
            % % (uses r_bar,q_bar, not the zero yields: same as the call above)
            % num_put = dVtau_put(:,cols_put) ./ dtau_put_rep(:,cols_put-1) ...
            %         + ((r_bar - q_bar) .* K_put(1:end-1,cols_put) ...
            %         - (K_put(2:end,cols_put) - K_put(1:end-1,cols_put)) ./ dtau_put_rep(:,cols_put-1)) ...
            %         .* slope_put(1:end-1,cols_put) ...
            %         + q_bar .* V_put(1:end-1,cols_put);
            %
            % % Dupire denominator
            % denom_put = 0.5 * (K_put(1:end-1,cols_put).^2) .* d2V_dK2_put(1:end-1,:);
            %
            % % Dupire
            % c_sigma_put = -num_put ./ denom_put;
            % c_sigma_put = c_sigma_put(:);


            c = [
             % cFeller1; cFeller2;% Feller condition
                    cV(:);               % V >= 0
                  ctau_call(:);         % Call monotonicity in tau
                  ctau_put(:);          % Put monotonicity in tau (calendar spread)
                  % cK_call(:);         % Call monotonicity along strike (last strike)
                  % cK_put(:);          % Put monotonicity along strike (first strike)
                  % cdf_call(:);        % Boundary slope for calls
                  % cdf_put(:);         % Boundary slope for puts
                  c_slope_call_full(:); % Slope Full Call
                  c_slope_put_full(:); % Sloper Full Put
                  cK2_call(:);          % Internal convexity for calls
                  cK2_put(:);           % Internal convexity for puts
                  % c_sigma_call(:);      % Dupire Call (commented out; Test)
                  % c_sigma_put(:) ;       % Dupire Put (commented out; Test)
                  c_moment(:)];       % Moments of the pricer finite up to tmax
               %disp(c(c > 0))
               %disp(max(c))
                ceq = [];
        else
            ceq = [];

            c = c_moment(:);
             %disp(max(c))
        end
end
