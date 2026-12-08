clear;
clc;
format long

data = [0	0	0	0	0	0
177.64691	84.60179	18.30626	5.03124	4.18505	1.87642
287.31324	145.69321	37.03555	13.40539	10.52477	6.25411
384.42785	201.76835	56.19556	22.57197	17.26689	11.46328
449.50402	247.22275	77.4394	33.71161	24.99045	18.35849
496.50764	287.31319	101.87549	46.47615	33.76664	27.07567
530.9947	324.26726	129.85531	61.84668	43.61915	36.86963
553.72895	359.66001	161.57629	80.33202	54.83168	47.10743
568.94615	393.01855	195.95513	101.98447	67.99914	57.14421
579.08839	424.07459	233.13883	127.35814	83.00279	66.72987
584.8692	452.60314	273.11727	156.28064	99.47404	76.01699
588.46792	478.24289	314.36425	187.67434	117.75692	85.11598
590.52956	500.67246	354.56218	221.70742	137.72998	94.96533
591.28548	520.94339	394.56344	258.25808	159.49712	104.89791
592.16379	537.73215	428.28403	294.77585	184.08335	115.25174
592.63534	552.19186	457.55389	330.54991	211.72878	126.37758
593.43184	563.85918	482.61206	363.43471	241.27441	138.05354
594.47772	574.32431	503.12765	393.69999	272.55616	149.9564
596.08516	582.13601	523.26935	418.6741	303.4039	161.68191
];

global k1 k2 N s count tspan x0 ii jj k1a k2a a T p
k1a = 2e-3;
k2a = 2e-5;
k1 = k1a;
k2 = k2a;
N = 100;
count = 0;
a = 3.2;
tspan = [0:10:180];
T = [25 10 5 1 0.5];
p=1; % 0:len(T)
x0 = [0 0 0 T(p) 200 300 300];
kp = [];
Yp = [];
% k1 refers kinetic constant that I catalyze
% k2 refers kinetic constant that H1-H2-H3 catalyze
% N refers numerical value of k1/k2
% s refers the location where the max R is
% count saves the fluorescence intensity value of each simulation
% tspan refers integration interval
% x0 refers initial concentrations of each species
% T refers initial concentrations of each I
% kp saves the most suitable values of k1 and k2
% Yp saves the most suitable values of simulated fluorescence intensity
% p chooses the different value of I
% ii/jj finds the location where the most suitable values of k1 and k2 is
% k1a/k2a refers initial value of k1/k2
% a refers fluorescence quantum yield
for i=1:N
    k1 = k1a+i*1e-4;
    for j=1:N
        k2 = k2a+j*1e-6;
        [t,Y] = ode45(@kinetics,tspan,x0);
        count = count+1;
        Y3(:,count) = a*Y(:,3);
    end
end

Y4 = data(:,p);
[m,n] = size(Y3);

for i=1:n
    R(i)=1-(sum((Y3(:,i)-Y4).^2)/sum((Y4-mean(Y4)).^2));
end

[R,s]=max(R);

c = 0;
for i=1:N
    for j=1:N
        c = c+1;
        if c==s 
           ii = i;
           jj = j;
        end
    end
end

k1 = k1a+ii*1e-4;
k2 = k2a+jj*1e-6;
Yp = Y3(:,s);

plot(t,Yp,'k','linewidth',2)
hold on
plot(t,Y4,'r','linewidth',2)
hold on

function [dx]=kinetics(t,x)
global k1 k2;
dx = zeros(7,1); %Initiate dx
dx(1) = k1*x(4)*x(5)-k1*x(6)*x(1)+k2*x(3)*x(5)-k2*x(1)*x(6); % 1 refers I-H1
dx(2) = k1*x(6)*x(1)-k1*x(7)*x(2)+k2*x(6)*x(1)-k2*x(2)*x(7); % 2 refers I-H1-H2
dx(3) = k1*x(7)*x(2)-k2*x(3)*x(5)+k2*x(2)*x(7); % 3 refers H1-H2-H3
dx(4) = -k1*x(4)*x(5)+k1*x(2)*x(7); % 4 refers I
dx(5) = -k1*x(4)*x(5)-k2*x(3)*x(5); % 5 refers H1
dx(6) = -k1*x(1)*x(6)-k2*x(1)*x(6); % 6 refers H2
dx(7) = -k1*x(2)*x(7)-k2*x(2)*x(7); % 7 refers H3
end

    