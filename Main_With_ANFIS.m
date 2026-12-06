clc;clear;close all;

%% Plot Settings

set(groot, 'DefaultAxesFontName', 'Times');
set(groot, 'DefaultAxesFontSize', 11);
set(groot, 'DefaultAxesFontWeight', 'normal');
set(groot, 'DefaultAxesGridAlpha', 0.25);
set(groot, 'DefaultAxesGridLineStyle', '--');
set(groot, 'DefaultAxesLineWidth', 1);
set(groot, 'DefaultAxesBox', 'on');
set(groot, 'DefaultLegendFontName', 'Times');
set(groot, 'DefaultLegendFontSize', 11);
set(groot, 'DefaultLegendFontWeight', 'normal');
set(groot, 'DefaultTextFontName', 'Times');
set(groot, 'DefaultTextFontSize', 11);
set(groot, 'DefaultTextFontWeight', 'normal');
set(groot, 'DefaultFigureColor', 'w');

%% Time Vector

Ts = 1;
tMax = 100;
t = 0:Ts:tMax;

%% Initialization

n = 5;
N = numel(t);

x = zeros(n,N);
x(:,1) = [0.9 0.5 0.01 0 0]';
u = zeros(2,N);

xHat = x;
xHat(:,1) = [0.7 0.2 0.1 0.2 0.1]';

%% Initialization for Desired Chemotherapy and Radiotherapy Signal

Rd = zeros(1,N);
Cd = Rd;

%% Observer Gains

L1 = 0.1*diag([1 1 1 1 1]);
L2 = 0.2*diag([1 1 1 1 1]);

ALPHA = 0.8;
BETA = 1.2;

%% Reaching Law Parameters

K1T = 0.001;
K2T = 0.01;

K1N = 0.5;
K2N = 0.5;

%% Outer Controller Gains

rhoT = 0.9;       % <1
phiT = 1.3;

rhoN = 0.9;       % <1 
phiN = 1.3;

%% Inner Control Parameters

rhoRC = 0.9;   % <1
phiRC = 1.3;

%% Reference Signals

Td = zeros(size(t));
Nd = ones(size(t));

%% Adaptive Gains

beta1 = 0.01;
beta2 = 0.01;
LHAT = zeros(2,N);
LHAT(:,1) = [0.1 0.1]';

%% SMC Gains

KT = 0.5;
KN = 0.5; 

KR = 0.1;
KC = 0.1;

%% MIISSMC 

INT_T = zeros(size(t));
INT_N = zeros(size(t));

LANDAT = 0.01;
LANDAN = 0.01;

%% PID

KpT = 0.01;
KpN = 0.1;
KdN = 0.1;
KdT = 0.1;

%% LOAD FIS

FIS = load('fis_models_1000ep.mat');


FIS = FIS.fis_models;
FisET = FIS{1};
FisEN = FIS{2};
FisER = FIS{3};
FisEC = FIS{4};

%% Timing For Outer Loop Control

rho = 0.9;
phi = 1.3;
THETA1 = min(2^((1+rho)/2)*K1T,2^((1+rho)/2)*K1N);
THETA2 = min(2^((1+phi)/2)*K2T,2^((1+phi)/2)*K2N);

kessi1 = THETA1;
kessi2= THETA2*2^((1-phi)/2);
rho1 = (1+rho)/2;
rho2= (1+phi)/2;

SettlingTime = (1/(kessi1*(1-rho1)))+1/(kessi2*(rho2-1));

%% Main Loop

for i=2:N


    %% Observer

    xHat(:,i) = FixedTimeObserver(x(:,i-1),xHat(:,i-1),u(:,i-1),Ts,...
                                                  L1,L2,ALPHA,BETA);

    %% System

    x(:,i) = TummorImmuneDynamics(x(:,i-1),u(:,i-1),Ts);
      
    %% FxT Control

    [Rd(i),Cd(i),Rdotd,Cdotd] = CalculateRdotdCdotd_ANFIS(xHat(:,i),...
                                                                             Rd(i-1),Cd(i-1),Ts,...
                                                                             K1T,K2T,K1N,K2N,...
                                                                             Td(i),Nd(i),...
                                                                             rhoT,phiT,...
                                                                             rhoN,phiN,...
                                                                             FisET,FisEN);

    [u(:,i),LHAT(:,i)] = FxTControlANFIS(xHat(:,i),Ts,Rd(i),Cd(i),Rdotd,Cdotd,...
                                                           rhoRC,phiRC,LHAT(:,i-1),...
                                                           beta1,beta2,FisER,FisEC);

    %% Saturation

    u(1,i) = max(0,min(1,u(1,i)));
    u(2,i) = max(0,min(1,u(2,i)));

end

figure
subplot(2,2,1)
plot(t,x(1,:),'r','LineWidth',1.5)
hold on
grid on
plot(t,xHat(1,:),'b--','LineWidth',1.3)
hold on
plot(t,Td,'k--','LineWidth',1.2)
legend('T','$\hat{T}$','iNTERpreter','latex')


subplot(2,2,2)
plot(t,x(2,:),'r','LineWidth',1.5)
hold on
grid on
plot(t,xHat(2,:),'b--','LineWidth',1.3)
hold on
plot(t,Nd,'k--','LineWidth',1.2)
legend('N','$\hat{N}$','iNTERpreter','latex')


subplot(2,2,3)
plot(t,x(4,:),'r','LineWidth',1.5)
hold on
grid on
plot(t,xHat(4,:),'b--','LineWidth',1.3)
hold on
plot(t,Rd,'k--','LineWidth',1.2)
legend('R','$\hat{R}$','iNTERpreter','latex')


subplot(2,2,4)
plot(t,x(5,:),'r','LineWidth',1.5)
hold on
grid on
plot(t,xHat(5,:),'b--','LineWidth',1.3)
hold on
% plot(t,Cd,'k--','LineWidth',1.2)
legend('C','$\hat{C}$','iNTERpreter','latex')


figure
plot(t,u)
legend('\alpha','q')

%% State Estimation

% figure
% subplot(3,2,1)
% plot(t,x(1,:),'r','LineWidth',1.5)
% hold on
% grid on
% plot(t,xHat(1,:),'b--','LineWidth',1.3)
% legend('T','$\hat{T}$','iNTERpreter','latex')
% xlabel('Time (Day)','InterPreter','latex')
% ylabel('T (Cells)')
% 
% subplot(3,2,2)
% plot(t,x(2,:),'r','LineWidth',1.5)
% hold on
% grid on
% plot(t,xHat(2,:),'b--','LineWidth',1.3)
% legend('N','$\hat{N}$','iNTERpreter','latex')
% xlabel('Time (Day)','InterPreter','latex')
% ylabel('N (Cells)')
% 
% 
% subplot(3,2,3)
% plot(t,x(3,:),'r','LineWidth',1.5)
% hold on
% grid on
% plot(t,xHat(3,:),'b--','LineWidth',1.3)
% legend('I','$\hat{I}$','iNTERpreter','latex')
% xlabel('Time (Day)','InterPreter','latex')
% ylabel('I (Cells)')
% 
% 
% subplot(3,2,4)
% plot(t,x(4,:),'r','LineWidth',1.5)
% hold on
% grid on
% plot(t,xHat(4,:),'b--','LineWidth',1.3)
% legend('R','$\hat{R}$','iNTERpreter','latex')
% xlabel('Time (Day)','InterPreter','latex')
% ylabel('R (Cells)')
% 
% 
% subplot(3,2,[5,6])
% plot(t,x(5,:),'r','LineWidth',1.5)
% hold on
% grid on
% plot(t,xHat(5,:),'b--','LineWidth',1.3)
% legend('C','$\hat{C}$','iNTERpreter','latex')
% xlabel('Time (Day)','InterPreter','latex')
% ylabel('C (Cells)')


%% Independency to Initial Conditions

% xIC1 = load('xIC1.mat');
% xIC1 = xIC1.xHat;
% 
% xIC2 = load('xIC2.mat');
% xIC2 = xIC2.xHat;
% 
% xIC3 = load('xIC3.mat');
% xIC3 = xIC3.xHat;
% 
% xIC4 = load('xIC4.mat');
% xIC4 = xIC4.xHat;
% 
% xIC5 = load('xIC5.mat');
% xIC5 = xIC5.xHat;
% 
% 
% figure
% subplot(1,2,1)
% plot(t,xIC1(1,:),'m','LineWidth',1.4)
% hold on
% grid on
% plot(t,xIC2(1,:),'g','LineWidth',1.4)
% hold on
% plot(t,xIC3(1,:),'b','LineWidth',1.4)
% hold on
% plot(t,xIC4(1,:),'r','LineWidth',1.4)
% hold on
% plot(t,xIC5(1,:),'color',[1 0.5 0],'LineWidth',1.2)
% hold on
% plot(t,Td,'k--','LineWidth',1.3)
% legend('IC_1','IC_2','IC_3','IC_4','IC_5','T_d')
% ylabel('Tumor Cells (T)')
% xlim([0 10])
% xlabel('Time (Day)','InterPreter','latex')
% 
% 
% subplot(1,2,2)
% plot(t,xIC1(2,:),'m','LineWidth',1.4)
% hold on
% grid on
% plot(t,xIC2(2,:),'g','LineWidth',1.4)
% hold on
% plot(t,xIC3(2,:),'b','LineWidth',1.4)
% hold on
% plot(t,xIC4(2,:),'r','LineWidth',1.4)
% hold on
% plot(t,xIC5(2,:),'color',[1 0.5 0],'LineWidth',1.2)
% hold on
% plot(t,Nd,'k--','LineWidth',1.3)
% legend('IC_1','IC_2','IC_3','IC_4','IC_5','N_d')
% ylabel('Healthy Cells (N)')
% xlim([0 10])
% xlabel('Time (Day)','InterPreter','latex')

