function [f_handle, nonlcon_handle] = make_cached_objcon_price(tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, N, V, vega,Price_constr)
    % --- Cached storage ---
    cache.p = [];
    cache.f = [];
    cache.c = [];
    cache.ceq = [];

    % --- Core function computing both objective and constraints ---
    f_and_constraints_price = @(p) objfun_and_constraints_price(p, tau_mat, K, theta_mat, S0, Yb_mat, Yt_mat, N, V, vega,Price_constr);

    % --- Objective wrapper ---
    f_handle = @(p) cached_eval(p, 'f');

    % --- Constraints wrapper ---
    nonlcon_handle = @(p) cached_eval(p, 'c');

    % --- Internal cached evaluation ---
    function varargout = cached_eval(p, type)
        if isempty(cache.p) || norm(p - cache.p) > 1e-12
            [cache.f, cache.c, cache.ceq] = f_and_constraints_price(p);
            cache.p = p;
        end
        switch type
            case 'f'
                varargout{1} = cache.f;
            case 'c'
                varargout{1} = cache.c;
                varargout{2} = cache.ceq;
        end
    end
end
