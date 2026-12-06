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

%% Timing

Ts = 1;
tMax = 100;
t = 0:Ts:tMax;


%% lOAD Data

uWithoutANFIS = load('uWithoutANFIS.mat');
uWithoutANFIS = uWithoutANFIS.u;

uANFIS = load('uANFIS.mat');
uANFIS = uANFIS.u;

R = load('R_Without_ANFIS.mat');
RwANFIS = R.R;

RANFIS = load('R_ANFIS.mat');
RANFIS = RANFIS.R;

%% pLOTS

figure
subplot 211
plot(t,uWithoutANFIS(1,:),'b','LineWidth',1.8)
hold on
grid on
plot(t,uANFIS(1,:),'r','LineWidth',1.5)
xlabel('Time (day)','InterPreter','latex')
ylabel('\alpha (Gy.day^{-1})','FontWeight','bold')
legend('Without ANFIS','ANFIS','FontSize',11)
yticks([0 0.1 0.5 1])



subplot 212
plot(t,uWithoutANFIS(2,:),'b','LineWidth',1.7)
hold on
grid on
plot(t,uANFIS(2,:),'r','LineWidth',1.4)
xlabel('Time (day)','InterPreter','latex')
ylabel('q (Mg.L^{-1}.day^{-1})','FontWeight','bold')
yticks([0 0.1 0.2 0.4 0.6])


figure
plot(t,RwANFIS,'color',[0 0.5 1],'LineWidth',1.9)
hold on
grid on
plot(t,RANFIS,'COLOR',[1 0.5 0],'LineWidth',1.4)
xlabel('Time (day)','InterPreter','latex')
ylabel('Radiation (Gy)','FontWeight','bold')
legend('Without ANFIS','ANFIS','FontSize',11)
