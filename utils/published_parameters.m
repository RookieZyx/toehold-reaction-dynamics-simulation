function P = published_parameters()
%PUBLISHED_PARAMETERS  Rate constants reported in Tables S1 and S2 of
%   Li et al., J. Am. Chem. Soc. 2023, 145, 2999-3007 (DOI 10.1021/jacs.2c11504).
%
%   P is a struct array with fields:
%     system      'nonS' (p-AAC: H1 + H2 + H3,  Table S1, Figure 1B)
%                 'S'    (AAC:   H1 + H2 + H3+, Table S2, Figure 1D)
%     T0          initial trigger concentration (nM); 0 = signal leakage
%     model       'aac' (SI Eqs. 1-8) or 'leakage' (SI Eqs. 9-15)
%     k1, k2      ka/kb for 'aac', kc/kd for 'leakage' (nM^-1 min^-1)
%     alpha_table alpha as printed in the table
%     alpha       alpha actually used to generate the published curves
%     R_table     goodness of fit printed in the table (this is R^2)
%     note        remarks
%
%   alpha differs from alpha_table in three rows:
%     S,    25 nM : printed 3.2, curve in Figure 1D generated with 3.1
%     S,     5 nM : printed 3.0, curve in Figure 1D generated with 3.2
%     nonS,  0 nM : printed 1.9, value used 1.94 (rounding in the table)
%   With alpha (not alpha_table) every curve and every R^2 is reproduced.
%
%   For the 0 nM (leakage) rows the column printed as kc/kd in Tables S1/S2
%   (1.11 and 1.19) is actually kd/kc; kc/kd = 0.905 and 0.836.

kb_floor = 'kb at lower bound of the original fitting grid (upper bound only)';

rows = {
% system  T0   model      k1        k2        alpha_tab alpha  R_table    note
 'nonS', 25,  'aac',     5.30e-3,  2.00e-9,  2.5,  2.5,   0.991198024671832, kb_floor
 'nonS', 10,  'aac',     3.90e-3,  2.00e-9,  2.4,  2.4,   0.980863834615716, kb_floor
 'nonS',  5,  'aac',     3.60e-3,  2.00e-9,  1.8,  1.8,   0.993197634618628, kb_floor
 'nonS',  1,  'aac',     6.40e-3,  2.00e-9,  2.5,  2.5,   0.997038548483455, kb_floor
 'nonS', 0.5, 'aac',     7.90e-3,  1.20e-8,  2.5,  2.5,   0.99932562629031,  ''
 'nonS',  0,  'leakage', 3.80e-5,  4.20e-5,  1.9,  1.94,  0.985471354948508, 'alpha printed rounded (1.94); Table S1 lists kc/kd = 1.11, which is kd/kc'
 'S',    25,  'aac',     2.80e-3,  2.90e-5,  3.2,  3.1,   0.994413428230795, 'alpha typo in Table S2 (3.2 printed, 3.1 used)'
 'S',    10,  'aac',     2.90e-3,  2.00e-6,  3.0,  3.0,   0.996316037935545, ''
 'S',     5,  'aac',     1.60e-3,  3.30e-5,  3.0,  3.2,   0.999209847221893, 'alpha typo in Table S2 (3.0 printed, 3.2 used)'
 'S',     1,  'aac',     3.60e-3,  9.00e-6,  3.2,  3.2,   0.997996627828823, ''
 'S',    0.5, 'aac',     4.70e-3,  5.00e-6,  3.2,  3.2,   0.999712129809049, ''
 'S',     0,  'leakage', 2.09e-5,  2.50e-5,  5.0,  5.0,   0.983619659248895, 'Table S2 lists kc/kd = 1.19, which is kd/kc'
};

P = struct('system', rows(:,1), 'T0', rows(:,2), 'model', rows(:,3), ...
           'k1', rows(:,4), 'k2', rows(:,5), 'alpha_table', rows(:,6), ...
           'alpha', rows(:,7), 'R_table', rows(:,8), 'note', rows(:,9));
end
