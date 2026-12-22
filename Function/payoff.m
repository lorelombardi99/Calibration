function [G,aS,aK,gd,S] = payoff(z,K,C,theta,type,L,U,x,figures)
% PAYOFF Fourier transform with respect to the log price x of the damped payoff of
% European calls and puts, truncated or untruncated, and the residue terms that turn
% the Fourier integral into the option price.
%
%   [G,aS,aK]     = payoff(z,K,C,theta,'untruncated')
%   [G,aS,aK]     = payoff(z,K,C,theta,'truncated',L,U)
%   [G,aS,aK,gd,S] = payoff(z,K,C,theta,type,L,U,x,figures)
%
% Inputs
%   z       row vector z = xi+1i*alpha on the line of integration Im z = alpha, with xi real (any
%           grid: half line or centred) and alpha the damping parameter: exp(i*z*x) =
%           exp(i*xi*x)*exp(-alpha*x), so the payoff is damped by exp(-alpha*x)
%   K       column vector of strikes (one row of G per strike)
%   C       scale, S = C*exp(x), usually C = S0
%   theta   +1 call, -1 put (scalar)
%   type    'truncated' (payoff set to zero outside [l,u] = [log(L/C),log(U/C)])
%           or 'untruncated'
%   L,U     lower and upper barriers of the truncated payoff (ignored if untruncated)
%   x       optional row vector of log prices for the damped payoff gd and the price S
%   figures optional, true to plot gd against its numerical inverse transform
%           (needs a centred grid xi with xi = 0 in the middle, as for fftshift)
%
% Outputs
%   G       Fourier transform ghat(z,k) = int exp(i*z*x) g(x,k) dx, numel(K) x numel(z)
%   aS,aK   coefficients of the residue term: the option price is
%               V = (1/pi) int_0^inf Re[ghat(z,k) phi(-z)] dxi + aS*S0*exp(-q*tau) + aK*K*exp(-r*tau)
%           with phi the discounted characteristic function of x = log(S_tau/C) and C = S0
%   gd      damped payoff exp(-alpha*x)*g(x,k) on the grid x (only if x is given)
%   S       C*exp(x)
%
% Truncated payoff: g = C*(theta*(exp(x)-exp(k)))^+ on [l,u], zero elsewhere. Its
% transform is an entire function of z, so every alpha is admissible and aS = aK = 0
% (Fusai, Germano, Marazzina 2016, Eq. (35), with alpha -> -alpha; Green, Fusai,
% Abrahams 2010, Eq. (3.26); Feng and Linetsky 2008, Eq. (4.7)). The removable
% singularities at xi = 0 for alpha = 0 and alpha = 1 are replaced by their limits.
%
% Untruncated payoff: the closed form G = C*exp((1+i*z)*k)/(i*z*(1+i*z)) is the same for
% calls and puts (Lewis 2001, Table 3.1) and has simple poles at z = 0 and z = i, i.e.
% alpha = 0 and alpha = 1. Moving the line of integration through a pole adds a residue
% (Lewis 2001; for all alpha, including the lines through the poles, Lee 2004, Theorem 5.1).
% In each interval of alpha the integral prices a different
% payoff g, and the residue term completes it to the call or put price:
%
%   alpha     payoff priced by the integral        Lee (2004, Table 1)       aS (call/put)    aK (call/put)
%   > 1       call  (S-K)^+                        call                        0 / -1           0 /  1
%   = 1       call - S/2                           half-covered call          1/2 / -1/2        0 /  1
%   (0,1)     call - S = -min(S,K)                 covered call =              1 /  0           0 /  1
%                                                  cash-secured put
%   = 0       put - K/2                            half-cash-secured put       1 /  0         -1/2 / 1/2
%   < 0       put   (K-S)^+                        put                         1 /  0          -1 /  0
%
% On the lines alpha = 0 and alpha = 1 the integral is a Cauchy principal value and the
% residue counts one half (Sokhotski-Plemelj). In the half-line form (1/pi) int_0^inf Re[...]
% the singular part cancels and the integrand is finite at xi -> 0, but G itself is
% infinite at xi = 0: evaluate it on a grid that avoids xi = 0 (midpoint rule, see pricer.m).
% Lee's alpha is ours minus 1 (he transforms in the log strike); his "hybrid" payoffs are the
% negatives of those in the table. With H(y) = 1 (y > 0), 1/2 (y = 0), 0 (y < 0):
%   call: aS = H(1-alpha), aK = -H(-alpha);   put: aS = -H(alpha-1), aK = H(alpha).

arguments
    z (1,:) double
    K (:,1) double {mustBePositive}
    C (1,1) double {mustBePositive}
    theta (1,1) double {mustBeMember(theta,[-1 1])}
    type {mustBeMember(type,{'truncated','untruncated'})} = 'untruncated'
    L (1,1) double = 0
    U (1,1) double = Inf
    x (1,:) double = []
    figures (1,1) logical = false
end

k = log(K/C); % log strikes, column vector
alpha = imag(z(1)); % damping parameter
H = @(y) (y > 0) + 0.5*(y == 0); % Heaviside step with H(0) = 1/2

switch type

    case 'truncated'

        l = log(L/C); % lower log barrier
        u = log(U/C); % upper log barrier
        if theta == 1 % call: support [max(l,k),u]
            a = max(l,k);
            b = u;
        else % put: support [l,min(k,u)], integrated from b = l to a
            a = min(k,u);
            b = l;
        end
        % exp(b*(1+i*z)) = exp(b)*Eb, exp(k+a*i*z) = exp(k)*Ea etc.: only the matrix Ea (strikes x
        % grid) and the row Eb are computed, which halves the time (needs u < 709, or exp(b) overflows)
        Ea = exp(a.*(1i*z));
        Eb = exp(b*(1i*z));
        G = C*((exp(b)*Eb-exp(a).*Ea)./(1+1i*z) - exp(k).*(Eb-Ea)./(1i*z));
        % Removable singularities: the formula gives 0/0 = NaN at z = 0 (alpha = 0, xi = 0) and
        % z = i (alpha = 1, xi = 0), where G is finite (entire function); replace G there by its
        % limit. z0 and z1 are logical masks of the grid nodes where this happens: at most one node
        % (xi = 0, the first node of the trapezoidal rule in pricer.m, or the centre of the grid of
        % the FFT check), but any xi is accepted. nnz counts these nodes, so that repmat copies the
        % column of limits (one per strike) into each of them.
        z0 = z == 0;
        if any(z0)
            G(:,z0) = repmat(C*(exp(b)-exp(a)-exp(k).*(b-a)),1,nnz(z0));
        end
        z1 = z == 1i;
        if any(z1)
            G(:,z1) = repmat(C*(b-a+exp(k-b)-exp(k-a)),1,nnz(z1));
        end
        % Strikes outside the window: the payoff is identically zero
        G(theta*(k-(theta == 1)*u-(theta == -1)*l) >= 0,:) = 0;
        aS = 0;
        aK = 0;

    case 'untruncated'

        % Lewis (2001, Table 3.1): C*(K/C)^(1+i*z)/(i*z*(1+i*z)), simple poles at z = 0 and z = i.
        % MIDPOINT RULE: if alpha = 0 or alpha = 1 the line of integration passes through a pole,
        % G is infinite at xi = 0 and the integral is a principal value; it must then be computed
        % with the midpoint rule, xi = (j+1/2)*dxi, j = 0,1,..., which avoids xi = 0 (pricer.m does
        % this). For all other alpha the trapezoidal rule, xi = j*dxi, is used.
        G = C*exp(k.*(1+1i*z))./(1i*z.*(1+1i*z));
        % Residue coefficients of the table above, call: aS = H(1-alpha), aK = -H(-alpha);
        % put: aS = -H(alpha-1), aK = H(alpha); one formula for theta = +1 and -1
        aS = theta*H(theta*(1-alpha));
        aK = -theta*H(-theta*alpha);

end

% Damped payoff on the grid x, for checks and plots
gd = [];
S = [];
if ~isempty(x)
    S = C*exp(x);
    g = C*max(theta*(exp(x)-exp(k)),0); % European payoff, numel(K) x numel(x)
    if strcmp(type,'truncated')
        g = g.*(x >= l).*(x <= u);
    else % payoff whose price is the integral, see the table above:
        % call - H(1-alpha)*S + H(-alpha)*K, written piecewise to avoid cancellation
        above = x > k;
        g = C*(above.*((1-H(1-alpha))*exp(x)-(1-H(-alpha))*exp(k)) ...
            + ~above.*(-H(1-alpha)*exp(x)+H(-alpha)*exp(k)));
    end
    gd = exp(-alpha*x).*g;
end

% Plot to compare the analytical damped payoff with the numerical inverse transform
% gd(x) = (1/2pi) int exp(-i*xi*x) ghat(xi+i*alpha,k) dxi on a centred grid (xi(1) = -xi(end)-dxi);
% only meaningful if gd is integrable, i.e. truncated payoff or untruncated with
% alpha > 1 (calls) or alpha < 0 (puts)
if figures && ~isempty(x)
    xi = real(z);
    gn = real(fftshift(fft(ifftshift(G(1,:))))*(xi(2)-xi(1))/(2*pi));
    figure, clf
    plot(x,gd(1,:),'g',x,gn,'r--',LineWidth=1)
    xlabel('x')
    ylabel('damped payoff')
    legend('analytical','numerical')
    if theta == 1
        title(sprintf('Damped %s call payoff, \\alpha = %g',type,alpha))
    else
        title(sprintf('Damped %s put payoff, \\alpha = %g',type,alpha))
    end
end

end
