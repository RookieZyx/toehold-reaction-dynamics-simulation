function dx = leakage_kinetics(~, x, kc, kd, variant)
%LEAKAGE_KINETICS  Signal-leakage (no trigger) AAC kinetic model (SI Eqs. 9-14).
%
%   dx = leakage_kinetics(t, x, kc, kd)             % 'published' (default)
%   dx = leakage_kinetics(t, x, kc, kd, 'si_eq14')
%
%   Species (concentrations in nM):
%     x(1) = H1.(H1.H2.H3)
%     x(2) = H1.H2         (also stands for H1.H2.(H1.H2.H3), SI Assumption 3)
%     x(3) = H1.H2.H3
%     x(4) = H1
%     x(5) = H2
%     x(6) = H3
%
%   Rate constants (nM^-1 min^-1):
%     kc : spontaneous (untriggered) hybridisation steps
%     kd : steps catalysed by spontaneously formed H1.H2.H3
%
%   variant:
%     'published' - the equations that produced the 0 nM rows of Tables
%                   S1/S2 and the 0 nM curves of Figure 1B/1D. In this form
%                   d[H1.H2.H3]/dt has no +kd*[H1.H2]*[H3] term.
%     'si_eq14'   - SI Eq. 14 as printed, which includes +kd*[H1.H2]*[H3].
%                   This form does NOT reproduce the published 0 nM values;
%                   it is provided for transparency only (see README).
%
%   Fluorescence output (SI Eq. 15): F(t) = alpha * [H1.H2.H3](t)

if nargin < 5 || isempty(variant)
    variant = 'published';
end

H1_H123 = x(1);
H12     = x(2);
H123    = x(3);
H1      = x(4);
H2      = x(5);
H3      = x(6);

dx = zeros(6, 1);
% SI Eq. 12  d[H1.(H1.H2.H3)]/dt
dx(1) =  kd*H123*H1 - kd*H1_H123*H2;
% SI Eq. 13  d[H1.H2]/dt
dx(2) =  kc*H1*H2 - kc*H12*H3 + kd*H1_H123*H2 - kd*H12*H3;
% SI Eq. 14  d[H1.H2.H3]/dt
dx(3) =  kc*H12*H3 - kd*H123*H1;
switch lower(variant)
    case 'published'
        % no additional term (as used for the published fits)
    case 'si_eq14'
        dx(3) = dx(3) + kd*H12*H3;
    otherwise
        error('leakage_kinetics:variant', 'Unknown variant "%s".', variant);
end
% SI Eq. 9   d[H1]/dt
dx(4) = -kc*H1*H2 - kd*H123*H1;
% SI Eq. 10  d[H2]/dt
dx(5) = -kc*H1*H2 - kd*H1_H123*H2;
% SI Eq. 11  d[H3]/dt
dx(6) = -kc*H12*H3 - kd*H12*H3;
end
