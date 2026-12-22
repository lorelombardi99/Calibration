function st = pricerSettings()
% PRICERSETTINGS Parameters of the Fourier pricer (pricer.m) and of the moment constraint
% (momentConstraint.m), in one place so that they stay consistent.
%
% Payoff and damping. The payoff of x = log(S_tau/S0) is damped by exp(-alpha*x), and the
% pricer needs the moment E[S_tau^alpha] to be finite. Moments of order 0 <= alpha <= 1
% are always finite; other orders need the moment constraint below. Choose one variant:
%
%   payoff         alpha        u    moment constraint
%   'truncated'    [3/2 -1/2]   20   yes   (paper; Fusai, Germano, Marazzina 2016, Eq. (35))
%   'truncated'    [1 0]        20   no
%   'untruncated'  [3/2 -1/2]   30   yes   (Lewis 2001, call and put)
%   'untruncated'  1/2          30   no    (Lewis 2001, covered call; one characteristic
%                                           function per maturity for calls and puts)
%
% The truncated payoff with alpha = 1/2 is not accurate and should not be used.
st.payoff = 'truncated';    % 'truncated' or 'untruncated'
st.alpha  = [3/2 -1/2];     % [alpha_call alpha_put], or a scalar for calls and puts
st.u      = 20;             % x_max: payoff truncated to [-u,u] in the log price (truncated
                            % payoff) and grid step dxi = pi/u in Fourier space (Nyquist)

% Moment constraint (only for alpha outside [0,1]). In the Heston model E[S_t^alpha]
% explodes at a finite time Tstar(alpha) (Andersen and Piterbarg 2007); calibration then
% requires Tstar > tmax at the orders alpha_call+alphaMargin and alpha_put-alphaMargin.
% The margin keeps alpha away from the edge of the interval of finite moments, where the
% aliasing error of the trapezoidal rule, of order exp(-2*u*alphaMargin), is not small.
st.alphaMargin = 0.5;
st.Tcap        = 100;       % years; cap on the explosion time, to keep the constraints finite

% Number of grid steps (nodes xi = 0, dxi, ..., ngrid*dxi; standard DFT grid, u = ngrid*dx)
st.ngrid = [];              % [] for the automatic rule; or a scalar or one value per maturity
st.L     = 30;              % rule: ngrid*dxi is where the decay bounds reach epsilon = exp(-L)
st.Nmin  = 64;              % minimum number of grid steps
st.Nmax  = 2^12;            % maximum number (reached only if the integrand decays very slowly)

end
