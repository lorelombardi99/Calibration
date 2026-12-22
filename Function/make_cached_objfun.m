function f_handle = make_cached_objfun(objfun_handle, varargin)
%MAKE_CACHED_OBJFUN Create a cached version of an objective function.
%
%   f_obj = make_cached_objfun(objfun_handle, args...)
%   Returns a function handle f_obj(p) that caches the last evaluation.
%
%   objfun_handle : handle to the original function (e.g. @objfun_prices)
%   varargin      : additional fixed arguments passed to objfun_handle
%
% Example:
    cache.p = [];
    cache.f = [];

    % "Internal" function that evaluates the objective only if needed
    function f = cached_eval(p)
        if isempty(cache.p) || any(p ~= cache.p)
            cache.f = objfun_handle(p, varargin{:});
            cache.p = p;
        end
        f = cache.f;
    end

    % Return the handle ready for fmincon
    f_handle = @cached_eval;
end
