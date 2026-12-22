function [c,Tstar] = momentConstraint(p,N,tmax)
% MOMENTCONSTRAINT Nonlinear inequality constraints c <= 0 for fmincon, which require
% that the moments used by the Fourier pricer (pricer.m) be finite up to the longest
% maturity tmax. They replace the sufficient condition rho*sigma < kappa, which is
% neither necessary nor sufficient at finite horizons (Andersen and Piterbarg 2007).
%
%   [c,Tstar] = momentConstraint(p,N,tmax)
%
% The pricer damps the payoff by exp(-alpha*x) and needs E[S_t^alpha] for the exponents
% st.alpha of pricerSettings.m. The moments of orders in [0,1] are always finite: then
% there is no constraint and c = [] (alpha = 1/2 with the untruncated payoff, alpha = [1 0] with the
% truncated payoff). Otherwise we impose finiteness at the orders alpha_call+alphaMargin
% (if alpha_call > 1) and alpha_put-alphaMargin (if alpha_put < 0), which keeps alpha away
% from the edge of the interval of finite moments, where the aliasing error of the
% trapezoidal rule is not small. The constraint of a factor and order is
%       c = tmax - Tstar <= 0   <=>   Tstar >= tmax,
% with Tstar capped at st.Tcap, because an infinite Tstar would make c infinite and spoil
% the finite differences of fmincon. The factors of the double Heston model are
% independent, hence one constraint per factor and order.
%
% The explosion times hold for the Heston and double Heston models with deterministic
% interest rates: ADAPT THIS CONSTRAINT when further models are added to charFun.m, unless
% alpha is in [0,1], where the moments are finite whenever the discounted S is a martingale.

st = pricerSettings();
alpha = st.alpha;
if isscalar(alpha)
    alpha = [alpha alpha];
end

orders = [];
if alpha(1) > 1
    orders(end+1) = alpha(1)+st.alphaMargin;
end
if alpha(2) < 0
    orders(end+1) = alpha(2)-st.alphaMargin;
end

c = [];
Tstar = [];
if isempty(orders)
    return
end

kappa = p(1:N);
sigma = p(2*N+1:3*N);
rho   = p(3*N+1:4*N);
for order = orders
    Tstar = [Tstar; momentExplosionTime(order,kappa(:),sigma(:),rho(:))]; %#ok<AGROW>
end
c = tmax-min(Tstar,st.Tcap);

end
