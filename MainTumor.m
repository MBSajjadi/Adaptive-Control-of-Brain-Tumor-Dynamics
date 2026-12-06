clc;clear;close all;

Ts = 1;
tMax = 100;
t = 0:Ts:tMax;

%% Initialization

n = 5;
N = numel(t);

x = zeros(n,N);
x(:,1) = [0.9 0.5 0.01 0 0]';

xHat = x;
xHat(:,1) = [0.9 0.5 0 0 0]';


u = zeros(2,N);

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
LHAT(:,1) = [0.01 0.01]';

%% Saturation

uMax = 1;

%% SMC Gains

KT = 1;
KN = 2; 

KR = 0.2;
KC = 0.2;

%% Fuzzy PID

KP = [0.1 0.1 2 1]';
KD = [0.01 0.05 0.01 0.01]';

%% TSMC Gains

KT_TSMC = 0.2;
KN_TSMC = 0.1;
KR_TSMC = 0.01;
KC_TSMC = 0.1;

alpha_T = 0.6;
alpha_N = 0.6;
beta_R = 0.01;
beta_C = 0.01;

%% Main Loop

for i=2:N
    %% Observer

    xHat(:,i) = FixedTimeObserver(x(:,i-1),xHat(:,i-1),u(:,i-1),Ts,...
                                                  L1,L2,ALPHA,BETA);

    %% System

    x(:,i) = TummorImmuneDynamics(x(:,i-1),u(:,i-1),Ts);
      
    %% FxT Control

    [Rd(i),Cd(i),Rdotd,Cdotd] = CalculateRdotdCdotd(xHat(:,i),Rd(i-1),Cd(i-1),Ts,...
                                                                             K1T,K2T,K1N,K2N,...
                                                                             Td(i),Nd(i),...
                                                                             rhoT,phiT,...
                                                                             rhoN,phiN);

    [u(:,i),LHAT(:,i)] = AdaptiveFXTControl(xHat(:,i),Ts,Rd(i),Cd(i),Rdotd,Cdotd,...
                                                                rhoRC,phiRC,LHAT(:,i-1),...
                                                                beta1,beta2);

        %% SMC  

%     [u(:,i),Rd(i),Cd(i)] =SMC(xHat(:,i),Rd(i-1),Cd(i-1),Ts,KT,KN,Td(i),Nd(i),KR,KC);

        %% Fuzzy PID

%         [u(:,i),Rd(i),Cd(i)] = FuzzyPID(xHat(:,i),xHat(:,i-1),...
%                                                      Rd(i-1),Cd(i-1),KP,KD);

    %% Terminal SMC

%     [u(:,i), Rd(i), Cd(i)] = TSMC(xHat(:,i), Rd(i-1), Cd(i-1),...
%                                               KT_TSMC, KN_TSMC, 0, 1,...
%                                               KR_TSMC, KC_TSMC,...
%                                               alpha_T,alpha_N,beta_R,beta_C);

    %% Saturation
    
    u(1,i) = max(0,min(uMax,u(1,i)));
    u(2,i) = max(0,min(uMax,u(2,i)));

%     if(abs(xHat(1,i))<= 1e-6)
%         u(1,i) = 0;
%     end

end

figure
subplot(3,2,1)
plot(t,x(1,:),'r','LineWidth',1.5)
hold on
grid on
plot(t,xHat(1,:),'b--','LineWidth',1.3)
hold on
plot(t,Td,'k--','LineWidth',1.2)
legend('T','$\hat{T}$','iNTERpreter','latex')


subplot(3,2,2)
plot(t,x(2,:),'r','LineWidth',1.5)
hold on
grid on
plot(t,xHat(2,:),'b--','LineWidth',1.3)
hold on
plot(t,Nd,'k--','LineWidth',1.2)
legend('N','$\hat{N}$','iNTERpreter','latex')


subplot(3,2,3)
plot(t,x(3,:),'r','LineWidth',1.5)
hold on
grid on
plot(t,xHat(3,:),'b--','LineWidth',1.3)
legend('I','$\hat{I}$','iNTERpreter','latex')


subplot(3,2,4)
plot(t,x(4,:),'r','LineWidth',1.5)
hold on
grid on
plot(t,xHat(4,:),'b--','LineWidth',1.3)
hold on
plot(t,Rd,'k--','LineWidth',1.2)
legend('R','$\hat{R}$','iNTERpreter','latex')


subplot(3,2,5)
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
