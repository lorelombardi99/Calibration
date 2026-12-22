% Evaluates objfun on a 2D grid: pp(idx_y) swept over y_vals (rows),
% pp(idx_x) swept over x_vals (columns), every other entry of pp held
% at p_base. Caps outlier loss values above `cap` and fills them by
% linear interpolation, so a few unstable/degenerate grid points don't
% break the contour. Used by compute_contour_grid.m for both the price
% (objfun_prices) and volatility (objfun_pvol) objectives.
%
% If smooth is true, applies a light Gaussian smoothing on top of the
% cap+fill step: some parameter pairs (e.g. double Heston's rho1 vs
% sigma1) are noisier than the others and, even after capping, leave a
% few isolated single-cell "islands" of tight, spurious contour loops;
% smoothing removes these without visibly affecting the overall shape
% of an otherwise-smooth grid, which is why it isn't applied by default.
%
% The outer loop (rows, y_vals) runs as parfor: pp is re-initialised
% from p_base inside the loop body (required for parfor -- it must be
% a fresh "temporary" each iteration, not carried over from outside),
% and each iteration only writes to its own row of Z, so this is a
% valid sliced-output parfor. Reuses the current parallel pool if one
% is already open (e.g. from random_start.m in the same session);
% otherwise MATLAB starts one, which costs ~20s the first time.
function Zfiltr = eval_grid(idx_x, idx_y, x_vals, y_vals, p_base, N, objfun, args, extra, cap, verbose, smooth)
    if nargin < 12
        smooth = false;
    end
    Z = zeros(length(y_vals), length(x_vals));
    parfor i = 1:length(y_vals)
        pp = p_base;
        pp(idx_y) = y_vals(i);
        row = zeros(1, length(x_vals));
        for j = 1:length(x_vals)
            pp(idx_x) = x_vals(j);
            row(j) = objfun(pp, args{:}, extra{:});
            if verbose
                fprintf('Z(%d,%d) = %.6f  [x = %.4f, y = %.4f]\n', i, j, row(j), x_vals(j), y_vals(i));
            end
        end
        Z(i,:) = row;
    end
    Zfiltr = Z;
    Zfiltr(Zfiltr > cap) = NaN;
    Zfiltr = fillmissing(Zfiltr, 'linear', 'EndValues', 'nearest');
    if smooth
        % Movmedian first: the artefacts are isolated single-cell spikes
        % (local pricer noise on a few grid points, not a diffuse noise
        % floor), and a median filter removes those cleanly without
        % blurring the real shape of the surface the way a wide Gaussian
        % window would. A light Gaussian pass afterwards just smooths
        % the resulting contour lines, which movmedian alone leaves
        % visibly jagged.
        Zfiltr = smoothdata(Zfiltr, 'movmedian', 5);
        Zfiltr = smoothdata(Zfiltr, 'gaussian', 5);
    end
end
