function dx = aac_kinetics(~, x, ka, kb)
%AAC_KINETICS  Target-triggered AAC kinetic model (SI Eqs. 1-7).
%
%   dx = aac_kinetics(t, x, ka, kb)
%
%   Species (concentrations in nM):
%     x(1) = T.H1        (also stands for H1.(H1.H2.H3), SI Assumption 3)
%     x(2) = T.H1.H2     (also stands for H1.H2.(H1.H2.H3))
%     x(3) = H1.H2.H3    (Y-shaped product, carries the reconstituted trigger Tr)
%     x(4) = T           (external trigger)
%     x(5) = H1
%     x(6) = H2
%     x(7) = H3 (H3 or H3+)
%
%   Rate constants (nM^-1 min^-1):
%     ka : steps catalysed by the intact trigger T            (k1 = k2 = k3)
%     kb : steps catalysed by the reconstituted trigger Tr    (k4 = k5 = k6)
%
%   Fluorescence output (SI Eq. 8, integrated with F(0) = 0):
%     F(t) = alpha * [H1.H2.H3](t)

T_H1   = x(1);
T_H12  = x(2);
H123   = x(3);
T      = x(4);
H1     = x(5);
H2     = x(6);
H3     = x(7);

dx = zeros(7, 1);
% SI Eq. 5  d[T.H1]/dt
dx(1) =  ka*T*H1 - ka*T_H1*H2 + kb*H123*H1 - kb*T_H1*H2;
% SI Eq. 6  d[T.H1.H2]/dt
dx(2) =  ka*T_H1*H2 - ka*T_H12*H3 + kb*T_H1*H2 - kb*T_H12*H3;
% SI Eq. 7  d[H1.H2.H3]/dt
dx(3) =  ka*T_H12*H3 - kb*H123*H1 + kb*T_H12*H3;
% SI Eq. 4  d[T]/dt
dx(4) = -ka*T*H1 + ka*T_H12*H3;
% SI Eq. 1  d[H1]/dt
dx(5) = -ka*T*H1 - kb*H123*H1;
% SI Eq. 2  d[H2]/dt
dx(6) = -ka*T_H1*H2 - kb*T_H1*H2;
% SI Eq. 3  d[H3]/dt
dx(7) = -ka*T_H12*H3 - kb*T_H12*H3;
end
