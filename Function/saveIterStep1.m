function stop = saveIterStep1(x, optimValues, state)
    stop = false;

    switch state
        
        %-------------------------------------------------------------
        % 1) FIRST INITIALISATION
        %-------------------------------------------------------------
        case 'init'
            assignin('base', 'fmincon_history_step1', []);
            assignin('base', 'fmincon_paramCount_step1', length(x));
            return;

        %-------------------------------------------------------------
        % 2) ACTUAL ITERATIONS
        %-------------------------------------------------------------
        case 'iter'

            % Retrieve history and parameter count
            history    = evalin('base', 'fmincon_history_step1');
            paramCount = evalin('base', 'fmincon_paramCount_step1');

            % fmincon fields
            iter          = getFieldSafe(optimValues, 'iteration', NaN);
            funccount     = getFieldSafe(optimValues, 'funccount', NaN);
            fval          = getFieldSafe(optimValues, 'fval', NaN);
            feas          = getFieldSafe(optimValues, 'constrviolation', NaN);
            stepsize      = getFieldSafe(optimValues, 'stepsize', NaN);
            firstorderopt = getFieldSafe(optimValues, 'firstorderopt', NaN);

            if isfield(optimValues,'searchdirection')
                norm_step = norm(optimValues.searchdirection);
            else
                norm_step = NaN;
            end

            % Fixed-size parameters
            x_params = nan(1, paramCount);
            x_params(1 : min(paramCount, numel(x))) = x(:)';

            % Final row always of equal length
            iterData = [iter, funccount, fval, feas, stepsize, ...
                        norm_step, firstorderopt, x_params];

            assignin('base','fmincon_history_step1', [history ; iterData]);
    end
end
