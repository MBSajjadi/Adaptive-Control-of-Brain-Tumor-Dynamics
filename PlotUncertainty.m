clc; clear; close all;

Ts = 1;
tMax = 100;
t = 0:Ts:tMax;

xHat10 = load('xHat10percent.mat'); xHat10 = xHat10.xHat;
xHat20 = load('xHat20percent.mat'); xHat20 = xHat20.xHat;
xHat30 = load('xHat30percent.mat'); xHat30 = xHat30.xHat;

stateIdx    = [1, 2, 4, 5];
stateLabels = {'T (Cells)', 'N (Cells)', 'R (Gy)', 'C (Mg.L^{-1})'};

figure('Position', [100 100 900 700])

for row = 1:4
    subplot(4, 1, row)

    plot(t, xHat10(stateIdx(row), :), 'r',  'LineWidth', 1.5); hold on
    plot(t, xHat20(stateIdx(row), :), 'b',  'LineWidth', 1.4)
    plot(t, xHat30(stateIdx(row), :), 'g',  'LineWidth', 1)

    grid on
    ylabel(stateLabels{row}, 'Interpreter', 'tex', 'FontWeight', 'bold')
    xlim([0 tMax])

    if row == 1
        legend('10% Uncertainty', '20% Uncertainty', '30% Uncertainty',...
            'Location', 'best')
    end
    if row == 4
        xlabel('Time (Day)')
    end
end