function stop = saveIterStep2(x, optimValues, state)
    stop = false;

    switch state
        
        %-------------------------------------------------------------
        % 1) INITIALISATION (before the iterations start)
        %-------------------------------------------------------------
        case 'init'
            assignin('base', 'fmincon_history_step2', []);
            assignin('base', 'fmincon_paramCount_step2', length(x));
            return;

        %-------------------------------------------------------------
        % 2) ITERATIONS
        %-------------------------------------------------------------
        case 'iter'

            % Retrieve history and fixed parameter count
            history    = evalin('base', 'fmincon_history_step2');
            paramCount = evalin('base', 'fmincon_paramCount_step2');

            % Fields available from fmincon
            iter          = getFieldSafe(optimValues, 'iteration', NaN);
            funccount     = getFieldSafe(optimValues, 'funccount', NaN);
            fval          = getFieldSafe(optimValues, 'fval', NaN);
            feas          = getFieldSafe(optimValues, 'constrviolation', NaN);
            stepsize      = getFieldSafe(optimValues, 'stepsize', NaN);
            firstorderopt = getFieldSafe(optimValues, 'firstorderopt', NaN);

            % Norm of the step
            if isfield(optimValues, 'searchdirection')
                norm_step = norm(optimValues.searchdirection);
            else
                norm_step = NaN;
            end

            % Fixed-size x parameters
            x_params = nan(1, paramCount);
            x_params(1:min(paramCount, length(x))) = x(:)';

            % Final row always with the same number of columns
            iterData = [iter, funccount, fval, feas, ...
                        stepsize, norm_step, firstorderopt, x_params];

            % Safe concatenation
            assignin('base', 'fmincon_history_step2', [history ; iterData]);
    end
end
