function results = reproduce_published(make_plots)
%REPRODUCE_PUBLISHED  Regenerate Tables S1/S2 and the simulated curves of
%   Figure 1B (p-AAC, non-S-shaped) and Figure 1D (AAC, S-shaped).
%
%   results = reproduce_published()        % table + check + figures
%   results = reproduce_published(false)   % table + check only
%
%   For every row of Tables S1/S2 the published constants are simulated and
%   compared with (i) the experimental data, giving R^2, and (ii) the
%   published simulated curve stored in data/*_simulated_published.csv.
%   The function stops with an error if any row is not reproduced.
%   Figures are written to results/.

if nargin < 1, make_plots = true; end
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root, 'models'), fullfile(root, 'utils'));

P = published_parameters();
tolR     = 5e-4;   % |R^2 - R_table|
tolCurve = 0.05;   % max |F_sim - F_published| (a.u.)

systems = {'nonS', 'S'};
for s = 1:2
    Dexp.(systems{s}) = load_kinetics_data(systems{s}, 'experimental');
    Dsim.(systems{s}) = load_kinetics_data(systems{s}, 'simulated');
end

fprintf('\n%-5s %6s %-8s %10s %10s %10s %6s %6s %9s %9s %9s  %s\n', ...
    'sys', 'T0/nM', 'model', 'k1', 'k2', 'k1/k2', 'a_tab', 'a', ...
    'R2_table', 'R2_calc', 'maxdF', 'status');
fprintf('%s\n', repmat('-', 1, 112));

n = numel(P);
results = struct('system', {}, 'T0', {}, 'R2', {}, 'max_curve_diff', {}, ...
                 'F', {}, 'ok', {});
all_ok = true;
for i = 1:n
    p   = P(i);
    De  = Dexp.(p.system);
    Ds  = Dsim.(p.system);
    col = find(De.T0 == p.T0, 1);
    F   = simulate_fluorescence(p.model, p.T0, p.k1, p.k2, p.alpha, De.t);
    R2  = r_squared(F, De.F(:, col));
    dF  = max(abs(F - Ds.F(:, col)));
    ok  = abs(R2 - p.R_table) < tolR && dF < tolCurve;
    all_ok = all_ok && ok;
    if ok, status = 'OK'; else, status = 'MISMATCH'; end
    fprintf('%-5s %6.1f %-8s %10.2e %10.2e %10.3g %6.2f %6.2f %9.4f %9.4f %9.3f  %s\n', ...
        p.system, p.T0, p.model, p.k1, p.k2, p.k1/p.k2, p.alpha_table, ...
        p.alpha, p.R_table, R2, dF, status);
    results(i) = struct('system', p.system, 'T0', p.T0, 'R2', R2, ...
                        'max_curve_diff', dF, 'F', F, 'ok', ok);
end
fprintf('%s\n', repmat('-', 1, 112));
fprintf('Notes:\n');
for i = 1:n
    if ~isempty(P(i).note)
        fprintf('  %-4s %4.1f nM: %s\n', P(i).system, P(i).T0, P(i).note);
    end
end

if make_plots
    outdir = fullfile(root, 'results');
    if ~exist(outdir, 'dir'), mkdir(outdir); end
    titles = {'Figure 1B: p-AAC (H1 + H2 + H3)', 'Figure 1D: AAC (H1 + H2 + H3+)'};
    files  = {'Figure1B_nonS.png', 'Figure1D_S.png'};
    colors = lines(6);
    for s = 1:2
        sys = systems{s};
        De  = Dexp.(sys);
        h = figure('Visible', 'off');
        hold on
        for c = 1:6
            idx = find(strcmp({results.system}, sys) & [results.T0] == De.T0(c), 1);
            plot(De.t, De.F(:, c), 'o', 'Color', colors(c, :), 'MarkerSize', 5);
            plot(De.t, results(idx).F, '-', 'Color', colors(c, :), 'LineWidth', 1.5);
        end
        hold off
        xlabel('Time (min)'); ylabel('F - F_0 (a.u.)'); title(titles{s});
        leg = arrayfun(@(v) sprintf('%g nM', v), De.T0, 'UniformOutput', false);
        lh = gobjects_compat(h);
        legend(lh(1:2:end), leg, 'Location', 'northwest');
        box on
        print(h, fullfile(outdir, files{s}), '-dpng', '-r150');
        close(h);
    end
    fprintf('Figures written to %s\n', outdir);
end

if all_ok
    fprintf('\nAll %d published rows reproduced.\n', n);
else
    error('reproduce_published:mismatch', ...
          'Some published rows were not reproduced (see table above).');
end
end

function lh = gobjects_compat(h)
% Plot handles in creation order (experimental, simulated, ...).
lh = flipud(findobj(get(h, 'CurrentAxes'), 'Type', 'line'));
end
