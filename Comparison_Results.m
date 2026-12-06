clc;clear;close all;

set(groot, 'DefaultAxesFontName', 'Times New Roman'); % Font name for x and y ticks
set(groot, 'DefaultAxesFontSize', 9); % Font size for x and y ticks
set(groot, 'DefaultAxesFontWeight', 'bold'); % Font weight for x and y ticks
set(groot, 'DefaultLegendFontName', 'Times New Roman'); % Font name for legend
set(groot, 'DefaultLegendFontSize', 9); % Font size for legend
set(groot, 'DefaultLegendFontWeight', 'bold'); % Font weight for legend

t =0:1:100;

%% State Variables

xProposed = load('xHatProposed.mat');
xProposed = xProposed.xHat;

xMIISSMC = load('xHatMIISSMC.mat');
xMIISSMC = xMIISSMC.xHat;

xTSMC = load('xHatTSMC.mat');
xTSMC = xTSMC.xHat;

xSMC = load('xHatSMC.mat');
xSMC = xSMC.xHat;

xFuzzyPID = load('xHatFuzzyPID.mat');
xFuzzyPID = xFuzzyPID.xHat;

%% Control Inputs

uProposed = load('uProposed.mat');
uProposed = uProposed.u;

uMIISSMC = load('uMIISSMC.mat');
uMIISSMC = uMIISSMC.u;

uTSMC = load('uTSMC.mat');
uTSMC = uTSMC.u;

uSMC = load('uSMC.mat');
uSMC = uSMC.u;

uFuzzyPID = load('uFuzzyPID.mat');
uFuzzyPID = uFuzzyPID.u;

%% Desired Signals

Rd = load('Rd');
Rd = Rd.Rd;

Cd = load('Cd');
Cd = Cd.Cd;

%% T, N

figure
subplot(2,1,1)
plot(t,xFuzzyPID(1,:),'Color',[0.2 0.6 1],'lINEwIDTh',1.2)
hold on
grid on
plot(t,xSMC(1,:),'g','LineWidth',1.3)
hold on
plot(t,xTSMC(1,:),'m','LINEwidth',1.2)
hold on
xlabel('Time (Day)','InterPreter','Latex')
ylabel('Tumor Cells (T)')
plot(t,xMIISSMC(1,:),'B','LineWidth',1.3)
hold on
plot(t,xProposed(1,:),'R','LineWidth',1.4)
hold on
plot(t,zeros(size(t)),'k--','LineWidth',1.3)
legend('FuzzyPID','SSMC','TSMC','MIISSMC','Proposed','T_d')




subplot(2,1,2)
plot(t,xFuzzyPID(2,:),'Color',[0.2 0.6 1],'lINEwIDTh',1.2)
hold on
grid on
plot(t,xSMC(2,:),'g','LineWidth',1.3)
hold on
grid on
plot(t,xTSMC(2,:),'m','LINEwidth',1.2)
hold on
xlabel('Time (Day)','InterPreter','Latex')
ylabel('Healthy Cells (N)')
plot(t,xMIISSMC(2,:),'B','LineWidth',1.3)
hold on
plot(t,xProposed(2,:),'R','LineWidth',1.4)
hold on
plot(t,ones(size(t)),'k--','LineWidth',1.3)
legend('FuzzyPID','SMC','TSMC','MIISSMC','Proposed','N_d')




%% R, C

figure
subplot(2,1,1)
plot(t,xFuzzyPID(4,:),'Color',[0.2 0.6 1],'lINEwIDTh',1.3)
hold on
grid on
plot(t,xSMC(4,:),'g','LineWidth',1.3)
hold on
grid on
plot(t,xTSMC(4,:),'m','LINEwidth',1.2)
hold on
grid on
xlabel('Time (Day)','InterPreter','Latex')
ylabel('Radiation (Gy)')
plot(t,xMIISSMC(4,:),'B','LineWidth',1.3)
hold on
plot(t,xProposed(4,:),'R','LineWidth',1.4)
hold on
plot(t,Rd,'k--','LineWidth',1.2)
legend('FuzzyPID','SSMC','TSMC','MIISSMC','Proposed','R_d')





subplot(2,1,2)
plot(t,xFuzzyPID(5,:),'Color',[0.2 0.6 1],'lINEwIDTh',1.2)
hold on
grid on
plot(t,xSMC(5,:),'g','LineWidth',1.3)
hold on
grid on
plot(t,xTSMC(5,:),'m','LineWidth',1.3)
hold on
xlabel('Time (Day)','InterPreter','Latex')
ylabel('Drug Concentration (Mg.L^{-1})')
plot(t,xMIISSMC(5,:),'B','LineWidth',1.3)
hold on
plot(t,xProposed(5,:),'R','LineWidth',1.4)
hold on
plot(t,-Cd,'k--','LineWidth',1.2)
legend('FuzzyPID','SMC','TSMC','MIISSMC','Proposed','C_d')


%% Figure for Control Inputs


figure
plot(t,uFuzzyPID(1,:),'Color',[0.2 0.6 1],'lINEwIDTh',1.2)
hold on
grid on
plot(t,uSMC(1,:),'g','LineWidth',1.3)
hold on
grid on
plot(t,uTSMC(1,:),'m','LineWidth',1.3)
hold on
xlabel('Time (Day)','InterPreter','Latex')
ylabel('Rate of Radiation Dose (Gy.day^{-1})')
plot(t,uMIISSMC(1,:),'B','LineWidth',2.5)
hold on
plot(t,uProposed(1,:),'R','LineWidth',1.7)
legend('FuzzyPID','SSMC','TSMC','MIISSMC','Proposed')
title('Control input \alpha')
yticks([0 0.04 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 1])




figure
plot(t,uFuzzyPID(1,:),'Color',[0.2 0.6 1],'lINEwIDTh',1.2)
hold on
grid on
plot(t,uSMC(2,:),'g','LineWidth',1.3)
hold on
grid on
plot(t,uTSMC(2,:),'m','LineWidth',1.6)
hold on
xlabel('Time (Day)','InterPreter','Latex')
ylabel('Drug Infusion Rate (Mg.L^{-1}.day^{-1})')
plot(t,uMIISSMC(2,:),'B','LineWidth',1.5)
hold on
plot(t,uProposed(2,:),'R','LineWidth',1.4)
legend('FuzzyPID','SSMC','TSMC','MIISSMC','Proposed')
title('Control input q')
