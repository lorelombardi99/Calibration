% Re-draws a previously computed contour pair from its saved .mat file
% (output/Z_<pair_name>.mat, written by compute_contour_grid.m) without
% recomputing the grid.
%
% pair_name: e.g. 'heston_rho_sigma', 'dh_rho1_sigma1', ... (see the
%            compute_contour_grid calls in contourplot_test.m for the
%            full list of names used there).
% plot_mode: 'price' | 'vol' | 'both' -- must be a subset of what was
%            actually computed and saved (e.g. you can't ask for 'vol'
%            if contourplot_test.m was run with plot_mode = 'price',
%            since Zfiltr_vol was never computed/saved in that case).
% layout_mode: 'separate' | 'overlay' -- only used when plot_mode = 'both'.
function replot_contour(pair_name, plot_mode, layout_mode)
    S = load(['output/Z_' pair_name '.mat']);
    plot_contour_pair(S, plot_mode, layout_mode);
end
