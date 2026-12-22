function Tstar = momentExplosionTime(order,kappa,sigma,rho)
% MOMENTEXPLOSIONTIME Explosion time of the moment E[S_t^order] in the Heston model.
%
%   Tstar = momentExplosionTime(order,kappa,sigma,rho) returns for each volatility
%   factor (kappa, sigma and rho are vectors of the same size) the time Tstar such
%   that E[S_t^order] is finite for t < Tstar and infinite for t >= Tstar, from
%   Andersen and Piterbarg (2007), Proposition 3.1. Tstar = Inf if the moment is
%   finite at all times. Tstar depends on kappa, sigma, rho and the order only: not
%   on the mean level vbar, the initial variance v0 or the interest rates. The moments
%   of order in [0,1] are always finite (S is a martingale and Jensen's inequality),
%   therefore Tstar = Inf for them. In the double Heston model the two factors are
%   independent, so E[S_t^order] is finite for t < min(Tstar over the factors).
%
%   Moment of order 'order' finite up to t_max  <=>  all(Tstar > t_max).
%
%   Writing the moment as a function of t, it satisfies a Riccati equation with
%       a = 2*(rho*sigma*order-kappa)/sigma^2,   b = order*(order-1)/sigma^2 > 0,
%   and discriminant D = a^2-4*b:
%       D < 0           : Tstar = 2*atan2(2*beta,a)/(beta*sigma^2), beta = sqrt(-D)/2;
%       D >= 0 , a > 0  : Tstar = log((a/2+gam)/(a/2-gam))/(gam*sigma^2), gam = sqrt(D)/2;
%       D >= 0 , a <= 0 : Tstar = Inf.

if order >= 0 && order <= 1
    Tstar = inf(size(kappa));
    return
end

a = 2*(rho.*sigma*order-kappa)./sigma.^2;
b = order*(order-1)./sigma.^2;
D = a.^2-4*b;

Tstar = inf(size(a));

% D < 0: the explosion always occurs
neg = D < 0;
beta = 0.5*sqrt(-D(neg));
Tstar(neg) = 2*atan2(2*beta,a(neg))./(beta.*sigma(neg).^2);

% D >= 0 and a > 0: the explosion occurs; with a <= 0 the moment never explodes
pos = (D >= 0) & (a > 0);
gam = 0.5*sqrt(D(pos));
x = 2*gam./a(pos); % in [0,1)
atc = ones(size(x)); % atanh(x)/x, which tends to 1 for x -> 0
big = x > 1e-8;
atc(big) = atanh(x(big))./x(big);
Tstar(pos) = 4*atc./(a(pos).*sigma(pos).^2);

end
