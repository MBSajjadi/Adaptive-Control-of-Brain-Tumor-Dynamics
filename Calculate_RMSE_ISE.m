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

%% Calculate RMSE and ISE
% Desired values
T_d = zeros(size(t));  % T_d = 0
N_d = ones(size(t));   % N_d = 1

% Tumor Cells (T) errors
e_T_FuzzyPID = xFuzzyPID(1,:) - T_d;
e_T_SMC = xSMC(1,:) - T_d;
e_T_TSMC = xTSMC(1,:) - T_d;
e_T_MIISSMC = xMIISSMC(1,:) - T_d;
e_T_Proposed = xProposed(1,:) - T_d;

% RMSE for Tumor Cells
RMSE_T_FuzzyPID = sqrt(mean(e_T_FuzzyPID.^2));
RMSE_T_SMC = sqrt(mean(e_T_SMC.^2));
RMSE_T_TSMC = sqrt(mean(e_T_TSMC.^2));
RMSE_T_MIISSMC = sqrt(mean(e_T_MIISSMC.^2));
RMSE_T_Proposed = sqrt(mean(e_T_Proposed.^2));

% ISE for Tumor Cells
ISE_T_FuzzyPID = trapz(t, e_T_FuzzyPID.^2);
ISE_T_SMC = trapz(t, e_T_SMC.^2);
ISE_T_TSMC = trapz(t, e_T_TSMC.^2);
ISE_T_MIISSMC = trapz(t, e_T_MIISSMC.^2);
ISE_T_Proposed = trapz(t, e_T_Proposed.^2);

% Healthy Cells (N) errors
e_N_FuzzyPID = xFuzzyPID(2,:) - N_d;
e_N_SMC = xSMC(2,:) - N_d;
e_N_TSMC = xTSMC(2,:) - N_d;
e_N_MIISSMC = xMIISSMC(2,:) - N_d;
e_N_Proposed = xProposed(2,:) - N_d;

% RMSE for Healthy Cells
RMSE_N_FuzzyPID = sqrt(mean(e_N_FuzzyPID.^2));
RMSE_N_SMC = sqrt(mean(e_N_SMC.^2));
RMSE_N_TSMC = sqrt(mean(e_N_TSMC.^2));
RMSE_N_MIISSMC = sqrt(mean(e_N_MIISSMC.^2));
RMSE_N_Proposed = sqrt(mean(e_N_Proposed.^2));

% ISE for Healthy Cells
ISE_N_FuzzyPID = trapz(t, e_N_FuzzyPID.^2);
ISE_N_SMC = trapz(t, e_N_SMC.^2);
ISE_N_TSMC = trapz(t, e_N_TSMC.^2);
ISE_N_MIISSMC = trapz(t, e_N_MIISSMC.^2);
ISE_N_Proposed = trapz(t, e_N_Proposed.^2);

% Total RMSE and ISE (combined T and N)
RMSE_Total_FuzzyPID = sqrt(mean([e_T_FuzzyPID.^2 + e_N_FuzzyPID.^2]));
RMSE_Total_SMC = sqrt(mean([e_T_SMC.^2 + e_N_SMC.^2]));
RMSE_Total_TSMC = sqrt(mean([e_T_TSMC.^2 + e_N_TSMC.^2]));
RMSE_Total_MIISSMC = sqrt(mean([e_T_MIISSMC.^2 + e_N_MIISSMC.^2]));
RMSE_Total_Proposed = sqrt(mean([e_T_Proposed.^2 + e_N_Proposed.^2]));

ISE_Total_FuzzyPID = trapz(t, e_T_FuzzyPID.^2 + e_N_FuzzyPID.^2);
ISE_Total_SMC = trapz(t, e_T_SMC.^2 + e_N_SMC.^2);
ISE_Total_TSMC = trapz(t, e_T_TSMC.^2 + e_N_TSMC.^2);
ISE_Total_MIISSMC = trapz(t, e_T_MIISSMC.^2 + e_N_MIISSMC.^2);
ISE_Total_Proposed = trapz(t, e_T_Proposed.^2 + e_N_Proposed.^2);

%% Display Results Table
fprintf('\n');
fprintf('═══════════════════════════════════════════════════════════════════════════════════════════\n');
fprintf('                          PERFORMANCE COMPARISON OF CONTROLLERS\n');
fprintf('═══════════════════════════════════════════════════════════════════════════════════════════\n');
fprintf('%-12s | %-15s | %-15s | %-15s | %-15s | %-15s\n', ...
    'Controller', 'RMSE T', 'ISE T', 'RMSE N', 'ISE N', 'Total RMSE');
fprintf('%-12s | %-15s | %-15s | %-15s | %-15s | %-15s\n', ...
    '', '', '', '', '', '');
fprintf('-------------------------------------------------------------------------------------------\n');

% FuzzyPID
fprintf('%-12s | %14.4f | %14.4f | %14.4f | %14.4f | %14.4f\n', ...
    'FuzzyPID', RMSE_T_FuzzyPID, ISE_T_FuzzyPID, RMSE_N_FuzzyPID, ISE_N_FuzzyPID, RMSE_Total_FuzzyPID);

% SMC
fprintf('%-12s | %14.4f | %14.4f | %14.4f | %14.4f | %14.4f\n', ...
    'SMC', RMSE_T_SMC, ISE_T_SMC, RMSE_N_SMC, ISE_N_SMC, RMSE_Total_SMC);

% TSMC
fprintf('%-12s | %14.4f | %14.4f | %14.4f | %14.4f | %14.4f\n', ...
    'TSMC', RMSE_T_TSMC, ISE_T_TSMC, RMSE_N_TSMC, ISE_N_TSMC, RMSE_Total_TSMC);

% MIISSMC
fprintf('%-12s | %14.4f | %14.4f | %14.4f | %14.4f | %14.4f\n', ...
    'MIISSMC', RMSE_T_MIISSMC, ISE_T_MIISSMC, RMSE_N_MIISSMC, ISE_N_MIISSMC, RMSE_Total_MIISSMC);

% Proposed
fprintf('%-12s | %14.4f | %14.4f | %14.4f | %14.4f | %14.4f\n', ...
    'Proposed', RMSE_T_Proposed, ISE_T_Proposed, RMSE_N_Proposed, ISE_N_Proposed, RMSE_Total_Proposed);

fprintf('═══════════════════════════════════════════════════════════════════════════════════════════\n');
fprintf('\n');

%% Create a formatted table using uitable
figure('Name', 'Performance Metrics', 'Position', [100, 100, 900, 250]);

% Create data matrix for table
Controllers = {'FuzzyPID'; 'SMC'; 'TSMC'; 'MIISSMC'; 'Proposed'};
RMSE_T = [RMSE_T_FuzzyPID; RMSE_T_SMC; RMSE_T_TSMC; RMSE_T_MIISSMC; RMSE_T_Proposed];
ISE_T = [ISE_T_FuzzyPID; ISE_T_SMC; ISE_T_TSMC; ISE_T_MIISSMC; ISE_T_Proposed];
RMSE_N = [RMSE_N_FuzzyPID; RMSE_N_SMC; RMSE_N_TSMC; RMSE_N_MIISSMC; RMSE_N_Proposed];
ISE_N = [ISE_N_FuzzyPID; ISE_N_SMC; ISE_N_TSMC; ISE_N_MIISSMC; ISE_N_Proposed];
Total_RMSE = [RMSE_Total_FuzzyPID; RMSE_Total_SMC; RMSE_Total_TSMC; RMSE_Total_MIISSMC; RMSE_Total_Proposed];
Total_ISE = [ISE_Total_FuzzyPID; ISE_Total_SMC; ISE_Total_TSMC; ISE_Total_MIISSMC; ISE_Total_Proposed];

% Find best values for highlighting
[~, best_RMSE_T] = min(RMSE_T);
[~, best_ISE_T] = min(ISE_T);
[~, best_RMSE_N] = min(RMSE_N);
[~, best_ISE_N] = min(ISE_N);
[~, best_Total_RMSE] = min(Total_RMSE);
[~, best_Total_ISE] = min(Total_ISE);

% Create table data
tableData = [RMSE_T, ISE_T, RMSE_N, ISE_N, Total_RMSE, Total_ISE];
columnNames = {'RMSE T', 'ISE T', 'RMSE N', 'ISE N', 'Total RMSE', 'Total ISE'};

% Create uitable
t = uitable('Data', tableData, ...
    'ColumnName', columnNames, ...
    'RowName', Controllers, ...
    'Position', [20, 20, 860, 200], ...
    'FontName', 'Times New Roman', ...
    'FontSize', 11);

% Set column widths
t.ColumnWidth = {100, 100, 100, 100, 100, 100};

%% Create detailed comparison plot
figure('Position', [100, 400, 600, 500]);

% Subplot for RMSE comparison
subplot(2,1,1)
bar_data_RMSE = [RMSE_T, RMSE_N, Total_RMSE]';
bar(bar_data_RMSE)
set(gca, 'XTickLabel', {'Tumor Cells', 'Normal Cells', 'Total'})
ylabel('RMSE Value')
title('RMSE Performance Comparison')
legend('FuzzyPID', 'SMC', 'TSMC', 'MIISSMC', 'Proposed', 'Location', 'best')
grid on

% Subplot for ISE comparison
subplot(2,1,2)
bar_data_ISE = [ISE_T, ISE_N, Total_ISE]';
bar(bar_data_ISE)
set(gca, 'XTickLabel', {'Tumor Cells', 'Normal Cells', 'Total'})
ylabel('ISE Value')
title('ISE Performance Comparison')
legend('FuzzyPID', 'SMC', 'TSMC', 'MIISSMC', 'Proposed', 'Location', 'best')
grid on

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
ylabel('Radiation Dose (Gy.day^{-1})')
plot(t,uMIISSMC(1,:),'B','LineWidth',1.3)
hold on
plot(t,uProposed(1,:),'R','LineWidth',1.5)
legend('FuzzyPID','SSMC','TSMC','MIISSMC','Proposed')
title('Control input \alpha')




figure
plot(t,uFuzzyPID(2,:),'Color',[0.2 0.6 1],'lINEwIDTh',1.2)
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

%% Display summary of best performers
fprintf('\n');
fprintf('═══════════════════════════════════════════\n');
fprintf('          BEST PERFORMERS SUMMARY\n');
fprintf('═══════════════════════════════════════════\n');
fprintf('Best RMSE for Tumor Cells:    %s (%.4f)\n', Controllers{best_RMSE_T}, RMSE_T(best_RMSE_T));
fprintf('Best ISE for Tumor Cells:     %s (%.4f)\n', Controllers{best_ISE_T}, ISE_T(best_ISE_T));
fprintf('Best RMSE for Normal Cells:   %s (%.4f)\n', Controllers{best_RMSE_N}, RMSE_N(best_RMSE_N));
fprintf('Best ISE for Normal Cells:    %s (%.4f)\n', Controllers{best_ISE_N}, ISE_N(best_ISE_N));
fprintf('Best Total RMSE:              %s (%.4f)\n', Controllers{best_Total_RMSE}, Total_RMSE(best_Total_RMSE));
fprintf('Best Total ISE:               %s (%.4f)\n', Controllers{best_Total_ISE}, Total_ISE(best_Total_ISE));
fprintf('═══════════════════════════════════════════\n');