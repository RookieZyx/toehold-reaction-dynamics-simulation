function [F, X] = simulate_fluorescence(model, T0, k1, k2, alpha, t, varargin)
%SIMULATE_FLUORESCENCE  Simulated fluorescence change F(t) = alpha*[H1.H2.H3].
%
%   F = simulate_fluorescence('aac',     T0, ka, kb, alpha, t)
%   F = simulate_fluorescence('leakage', 0,  kc, kd, alpha, t)
%   F = simulate_fluorescence('leakage', 0,  kc, kd, alpha, t, 'si_eq14')
%
%   Initial conditions follow the SI (Assumption 4 and Experimental
%   Section): [H1]0 = 200 nM, [H2]0 = 300 nM, [H3]0 = 300 nM, [T]0 = T0.
%   t is the output time vector (min). X returns all species.

H0 = [200 300 300];
opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);
t = t(:);

switch lower(model)
    case 'aac'
        x0  = [0 0 0 T0 H0];
        rhs = @(tt, x) aac_kinetics(tt, x, k1, k2);
    case 'leakage'
        if T0 ~= 0
            warning('simulate_fluorescence:T0', ...
                    'Leakage model ignores T0 (no trigger).');
        end
        x0  = [0 0 0 H0];
        rhs = @(tt, x) leakage_kinetics(tt, x, k1, k2, varargin{:});
    otherwise
        error('simulate_fluorescence:model', 'Unknown model "%s".', model);
end

[~, X] = ode45(rhs, t, x0, opts);
if numel(t) == 2          % ode45 returns all steps when given only [t0 tf]
    X = X([1 end], :);
end
F = alpha * X(:, 3);
end
