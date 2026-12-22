function [V,ngrid,u,Vcall,Vput] = pricer(p,tau,K,theta,S0,Ym,Yn,N,st)
% PRICER European call and put prices in the Heston and double Heston models with the
% Fourier formula of Lewis (2001), with the truncated or the untruncated payoff
% (payoff.m), for a surface of options with one maturity per row. Deterministic interest
% rates only (see Test_22_12 for the version with stochastic interest rates).
%
%   [V,ngrid,u,Vcall,Vput] = pricer(p,tau,K,theta,S0,Ym,Yn,N,st)
%
% Inputs
%   p       model parameters [kappa; vbar; sigma; rho; v0], N values each (N = 1 Heston,
%           N = 2 double Heston)
%   tau     maturities: nT x 1 vector or nT x nK matrix with equal entries in each row
%   K       strikes, nT x nK matrix (one maturity per row)
%   theta   +1 call, -1 put, nT x nK; selects V from Vcall and Vput
%   S0      spot price
%   Ym, Yn  yields of the base (foreign, dividend yield q) and term (domestic, r)
%           currencies, nT x 1 or nT x nK with equal entries in each row
%   N       number of volatility factors
%   st      settings (pricerSettings.m by default):
%             st.payoff  'untruncated' or 'truncated'
%             st.alpha   damping exponent: a scalar for calls and puts together, or
%                        [alpha_call alpha_put]
%             st.u       half-width of the interval [-u,u] in the log price x: the payoff
%                        is truncated to it (truncated payoff only) and it sets the grid
%                        step dxi = pi/u in Fourier space (Nyquist relation)
%             st.ngrid   number of grid steps: [] for the automatic rule below, or a
%                        scalar, or an nT x 1 vector (one per maturity)
%             st.L, st.Nmin, st.Nmax   parameters of the automatic rule
%
% Outputs
%   V       prices of the options selected by theta, nT x nK
%   ngrid   number of grid steps per maturity, nT x 1
%   u       half-width of the interval in real space, as used
%   Vcall   call prices at all (tau,K), nT x nK
%   Vput    put prices at all (tau,K), nT x nK
%
% By Plancherel's theorem the price of the payoff g(x,k) of x = log(S_tau/S0) is

%   V = (1/pi) int_0^inf Re[ghat(z,k) phi(-z,tau|v_0)] dxi + aS*S0*exp(-q*tau) + aK*K*exp(-r*tau),  z = xi+i*alpha,
% where ghat(z,k) = int exp(i*z*x) g(x,k) dx is the Fourier transform of the payoff, phi(-z,tau|v_0) 
% = exp(-r*tau)*E[exp(-i*z*X)] with z = xi+i*alpha is the discounted conditional characteristic function, so that the moment of order
% alpha must be finite, and aS, aK are the residue terms
% returned by payoff.m (zero for the truncated payoff and, for the untruncated payoff,
% for alpha > 1 for calls and alpha < 0 for puts).

% The characteristic function does not depend on the strike nor on the option type, only
% on the maturity and on alpha. It is computed once per maturity if a single alpha prices
% calls and puts (e.g. the default: untruncated payoff with alpha = 1/2, for which calls
% and puts follow from the same integral with different residue terms), and twice per
% maturity if calls and puts have different alpha (e.g. truncated payoff with alpha = 1
% for calls and 0 for puts). In the latter case only the types requested by theta are
% computed unless Vcall and Vput are requested.
%
% Moments E[S_tau^alpha] with 0 <= alpha <= 1 are always finite; outside [0,1] they must
% be finite up to the longest maturity (momentConstraint.m).

arguments
    p(:,1) double
    tau double {mustBePositive}
    K double {mustBePositive}
    theta double
    S0 (1,1) double {mustBePositive}
    Ym double
    Yn double
    N (1,1) double {mustBePositive}
    st struct = struct()
end
if isempty(fieldnames(st))
    st = pricerSettings();
end

[nT,nK] = size(K);
tau = tau(:,1); % one maturity per row
Ym = Ym(:,1);
Yn = Yn(:,1);
if isscalar(theta)
    theta = theta*ones(nT,nK);
end

if numel(p) ~= 5*N
    error('pricer:parameters','p has %d elements; with N = %d it needs %d', ...
        numel(p),N,5*N)
end

% Payoff, damping and grid in real space
alpha = st.alpha;
if isscalar(alpha)
    alpha = [alpha alpha]; % [call put]
end
u = st.u; % payoff truncated to [-u,u] (truncated payoff); grid step dxi = pi/u
dxi = pi/u;
C = S0; % scale parameter such that S = C*exp(x)
L = C*exp(-u); % barriers of the truncated payoff
U = C*exp(u);

% Which option types to compute
wantCall = nargout > 3 || any(theta(:) > 0);
wantPut  = nargout > 3 || any(theta(:) < 0);
oneAlpha = alpha(1) == alpha(2);

Vcall = nan(nT,nK);
Vput  = nan(nT,nK);
ngrid = zeros(nT,1);

for j = 1:nT % loop over maturities

    tau_j = tau(j);
    k = K(j,:).'; % strikes of this maturity, column vector

    % Number of grid steps: the integrand is negligible beyond xi_max, which depends
    % on the maturity and on the parameters through two decay mechanisms of the
    % characteristic function of each volatility factor: the Gaussian exp(-wj*xi^2/2)
    % of the Black-Scholes-like regime (small sigma), where wj = int_0^tau E[v_t] dt is
    % the expected total variance, and exp(-gj*xi) for large xi (Lee 2004, Appendix
    % A.2). We take the smallest xi_max such that the sum over the factors of the slower
    % of the two exponents, min(wj*xi^2/2,gj*xi), reaches L; this gives n = xi_max/dxi
    % grid steps (rounded up), i.e. the nodes xi = 0, dxi, ..., n*dxi. As in a standard DFT grid
    % with 2*n points on the whole axis, x_max = u = n*dx and dx*dxi = pi/n; the end nodes
    % -n*dxi and n*dxi are the same point of the periodic grid and have weight 1/2 each.
    % The bounds hold for the characteristic function on the real axis; on the line
    % Im(-z) = -alpha it is not larger if 0 <= alpha <= 1 and the rule is then conservative.
    if ~isempty(st.ngrid)
        if isscalar(st.ngrid)
            ngrid(j) = st.ngrid;
        else
            ngrid(j) = st.ngrid(j);
        end
    else
        ngrid(j) = gridRule(tau_j,p,N,st.L,u,st.Nmax);
        ngrid(j) = min(max(ngrid(j),st.Nmin),st.Nmax);
    end
    n = ngrid(j);

    for type = [1 -1] % call, put

        if (type == 1 && ~wantCall) || (type == -1 && ~wantPut)
            continue
        end
        a = alpha((3-type)/2); % alpha(1) calls, alpha(2) puts

        % Grid in Fourier space. On the lines alpha = 0 and alpha = 1 the transform of the
        % untruncated payoff has a pole at xi = 0: midpoint rule, which avoids the node
        % xi = 0; otherwise trapezoidal rule.
        if strcmp(st.payoff,'untruncated') && (a == 0 || a == 1)
            xi = dxi*((0:n-1)+0.5);
            w = dxi*ones(n,1);
        else
            xi = dxi*(0:n);
            w = dxi*ones(n+1,1);
            w([1 end]) = dxi/2;
        end

        z = xi+1i*a; % line of integration Im z = alpha

        % Discounted characteristic function at -z, where Im(-z) = -alpha: once per maturity
        % if calls and puts share alpha (and the grid), otherwise once per option type
        if type == 1 || ~oneAlpha || ~wantCall
            %phi = charFun(conj(z),tau_j,Ym(j),Yn(j),p,N); % for the form with conj below
            phi = charFun(-z,tau_j,Ym(j),Yn(j),p,N);
            I = [];
        end

        % Fourier transform of the payoff at z for all the strikes of this maturity and residues
        [G,aS,aK] = payoff(z,k,C,type,st.payoff,L,U);

        % Integral: trapezoidal (or midpoint) rule; with the untruncated payoff and a
        % single alpha the integral is the same for calls and puts (only the residue
        % differs), so it is computed once
        if isempty(I) || strcmp(st.payoff,'truncated')
            % Last two lines of Eq. (Lewis) in the paper; they give the same result because the
            % payoff and the density are real. The first needs also phi at conj(z), see above.
            %I = real(conj(G)*(w.*phi(:)))/pi; % Re[conj(ghat(z,k))*phi(conj(z))]
            I = real(G*(w.*phi(:)))/pi; % Re[ghat(z,k)*phi(-z,tau|v_0)]
        end
        Vj = I + aS*S0*exp(-Ym(j)*tau_j) + aK*k*exp(-Yn(j)*tau_j);

        if type == 1
            Vcall(j,:) = Vj.';
        else
            Vput(j,:) = Vj.';
        end

    end % end loop over option types

end % end loop over maturities

V = Vput;
V(theta > 0) = Vcall(theta > 0);

end


function n = gridRule(tau,p,N,L,u,Nmax)
% Number of grid steps from the decay bounds of the characteristic function (see above).
% These bounds hold for the Heston and double Heston models with deterministic interest
% rates: ADAPT THIS RULE when further models are added to charFun.m, or set st.ngrid.

kappa = p(    1:  N);
vbar  = p(  N+1:2*N);
sigma = p(2*N+1:3*N);
rho   = p(3*N+1:4*N);
v0    = p(4*N+1:5*N);

gj = sqrt(max(1-rho.^2,0)).*(v0+kappa.*vbar*tau)./sigma;
ek = tau*ones(size(kappa)); % (1-exp(-kappa*tau))/kappa, equal to tau if kappa = 0
pos = kappa > 0;
ek(pos) = -expm1(-kappa(pos)*tau)./kappa(pos);
wj = max(vbar*tau+(v0-vbar).*ek,0);
hi = max(max(L./gj),max(sqrt(2*L./wj))); % upper bound of xi_max
if ~isfinite(hi)
    n = Nmax;
    return
end
lo = 0; % bisection
for it = 1:24
    mid = (lo+hi)/2;
    if sum(min(wj*mid^2/2,gj*mid)) >= L
        hi = mid;
    else
        lo = mid;
    end
end
n = ceil(hi*u/pi);

end

