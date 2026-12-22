function phi = charFun(z,tau,q,r,p,N)
% CHARFUN Discounted conditional characteristic function exp(-r*tau)*E[exp(i*z*X)] of the
% log price X = log(S_tau/S0) in the Heston (N = 1) and double Heston (N = 2) models, with
% deterministic interest rates.
%
%   phi = charFun(z,tau,q,r,p,N)
%
% Inputs
%   z         complex argument, row vector. With z = xi+1i*alpha, the pricer calls charFun(-z,...),
%             or equivalently charFun(conj(z),...); both arguments have imaginary part -alpha
%   tau       maturity (scalar)
%   q, r      yields of the base (foreign, dividend yield) and term (domestic) currencies
%             for this maturity (scalars)
%   p         model parameters, column vector [kappa; vbar; sigma; rho; v0], N values each
%   N         number of volatility factors
%
% To add a model, add its characteristic function here and adapt also the parts of the
% code that hold for the Heston model only: gridRule in pricer.m (decay of the
% characteristic function) and momentConstraint.m / momentExplosionTime.m (finiteness of
% the moments).

kappa = p(    1:  N);
vbar  = p(  N+1:2*N);
sigma = p(2*N+1:3*N);
rho   = p(3*N+1:4*N);
v0    = p(4*N+1:5*N);

c = kappa-rho.*sigma*1i.*z;
h = z.^2+1i*z;

d = sqrt(c.^2+sigma.^2.*h);
g = (c-d)./(c+d);
E = exp(-d*tau);
phi = exp((-r+1i*z*(r-q))*tau ...
      + (kappa.*vbar./sigma.^2).'*((c-d)*tau+2*log((1-g)./(1-g.*E))) ...
      + (v0./sigma.^2).'*((c-d).*(1-E)./(1-g.*E)));

end
