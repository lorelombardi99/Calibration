function [f_handle, nonlcon_handle] = make_cached_objcon_vol(tau_mat, tau_mat0, K, K0, theta_mat, S0, ...
                                                        Yb_mat, Yb_mat0, Yt_mat, Yt_mat0, ...
                                                        N, vol0, opflag_mat, mid_col_index, Vol_constr, n_constr_vol)
    % --- Cached storage ---
    cache.p = [];
    cache.f = [];
    cache.c = [];
    cache.ceq = [];

    % --- Core function computing both objective and constraints ---
    f_and_constraints = @(p) objfun_and_constraints_vols(...
        p, tau_mat, tau_mat0, K, K0, theta_mat, S0, ...
        Yb_mat, Yb_mat0, Yt_mat, Yt_mat0, ...
        N, vol0, opflag_mat, mid_col_index,Vol_constr, n_constr_vol);

    % --- Objective wrapper ---
    f_handle = @(p) cached_eval(p, 'f');

    % --- Constraints wrapper ---
    nonlcon_handle = @(p) cached_eval(p, 'c');

    % --- Internal cached evaluation ---
    function varargout = cached_eval(p, type)
        if isempty(cache.p) || any(p ~= cache.p)
            [cache.f, cache.c, cache.ceq] = f_and_constraints(p);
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
