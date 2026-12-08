function fit = fit_kinetics(system, T0, varargin)
%FIT_KINETICS  Fit rate constants to one experimental curve by grid search,
%   the procedure used to obtain Tables S1/S2.
%
%   fit = fit_kinetics(system, T0, 'Name', value, ...)
%
%   system : 'nonS' (p-AAC) or 'S' (AAC with H3+)
%   T0     : trigger concentration of the curve (25, 10, 5, 1, 0.5 or 0 nM).
%            T0 = 0 fits the leakage model (kc, kd); otherwise the
%            target-triggered model (ka, kb).
%
%   Options (defaults reproduce the published grid around the published value):
%     'alpha'   fluorescence scaling factor, held fixed (published value)
%     'k1'      vector of k1 values to test  (ka or kc)
%     'k2'      vector of k2 values to test  (kb or kd)
%     'variant' leakage variant, 'published' (default) or 'si_eq14'
%     'plot'    true/false (default false)
%
%   As in the original analysis, alpha is set by the user and only k1, k2
%   are searched. Every grid point, including the first, is evaluated.
%
%   Example (reproduces the S-shaped 1 nM row of Table S2):
%     fit = fit_kinetics('S', 1, 'alpha', 3.2, ...
%                        'k1', (30:0.5:42)*1e-4, 'k2', (5:0.5:13)*1e-6);

root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root, 'models'), fullfile(root, 'utils'));

P   = published_parameters();
idx = find(strcmp({P.system}, system) & [P.T0] == T0, 1);
if isempty(idx)
    error('fit_kinetics:input', 'No published curve for %s, %g nM.', system, T0);
end
p0 = P(idx);

opt = struct('alpha', p0.alpha, ...
             'k1', p0.k1 * linspace(0.5, 1.5, 41), ...
             'k2', p0.k2 * linspace(0.5, 1.5, 41), ...
             'variant', 'published', 'plot', false);
for a = 1:2:numel(varargin)
    name = lower(varargin{a});
    if ~isfield(opt, name)
        error('fit_kinetics:option', 'Unknown option "%s".', varargin{a});
    end
    opt.(name) = varargin{a + 1};
end

D   = load_kinetics_data(system, 'experimental');
col = find(D.T0 == T0, 1);
y   = D.F(:, col);

if T0 == 0
    model = 'leakage'; extra = {opt.variant};
else
    model = 'aac';     extra = {};
end

n1 = numel(opt.k1); n2 = numel(opt.k2);
R2 = -inf(n1, n2);
for i = 1:n1
    for j = 1:n2
        F = simulate_fluorescence(model, T0, opt.k1(i), opt.k2(j), ...
                                  opt.alpha, D.t, extra{:});
        R2(i, j) = r_squared(F, y);
    end
end
[R2best, s] = max(R2(:));
[ib, jb]    = ind2sub(size(R2), s);

fit.system = system;
fit.T0     = T0;
fit.model  = model;
fit.k1     = opt.k1(ib);
fit.k2     = opt.k2(jb);
fit.ratio  = fit.k1 / fit.k2;
fit.alpha  = opt.alpha;
fit.R2     = R2best;
fit.R2grid = R2;
fit.F      = simulate_fluorescence(model, T0, fit.k1, fit.k2, fit.alpha, D.t, extra{:});
fit.t      = D.t;
fit.on_grid_edge = ib == 1 || ib == n1 || jb == 1 || jb == n2;

fprintf('%s, %g nM (%s): k1 = %.3e, k2 = %.3e, k1/k2 = %.3g, alpha = %g, R^2 = %.4f\n', ...
        system, T0, model, fit.k1, fit.k2, fit.ratio, fit.alpha, fit.R2);
if fit.on_grid_edge
    warning('fit_kinetics:edge', ...
        'Best value lies on the edge of the grid; widen the k1/k2 range.');
end

if opt.plot
    figure; plot(D.t, y, 'ro', D.t, fit.F, 'k-', 'LineWidth', 1.5);
    xlabel('Time (min)'); ylabel('F - F_0 (a.u.)');
    legend('experiment', 'fit', 'Location', 'northwest');
    title(sprintf('%s, %g nM', system, T0));
end
end
