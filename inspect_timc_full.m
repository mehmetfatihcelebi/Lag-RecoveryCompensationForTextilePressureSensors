%% ========================================================================
%  INSPECT FULL timc_raw.csv RECORDING (ALL CYCLES & DRIFT OVERVIEW)
%  ========================================================================
clear; clc; close all;

T_timc = readtable('timc_raw.csv');
Ts = 0.1;
N  = height(T_timc);
t  = (0:N-1)' * Ts;

u = T_timc.Force_raw;
y = T_timc.Sensor_raw;

fprintf('Total samples: %d (%.1f s = %.2f min)\n', N, t(end), t(end)/60);
fprintf('Force range  : [%.3f, %.3f] N\n', min(u), max(u));
fprintf('Sensor range : [%.3f, %.3f] pF\n', min(y), max(y));

figure('Name', 'Full timc_raw.csv Overview', 'Color', 'w', 'Position', [80 100 1150 560]);

subplot(2,1,1);
plot(t, u, 'k-', 'LineWidth', 1.2); hold on;
xline(5360*Ts, 'g--', 'ID start (5360)', 'LabelVerticalAlignment', 'bottom');
xline(6246*Ts, 'r--', 'VAL start (6246)', 'LabelVerticalAlignment', 'bottom');
xline(7164*Ts, 'r--', 'VAL end (7164)', 'LabelVerticalAlignment', 'bottom');
grid on; box on; xlim([0, t(end)]);
ylabel('Force u(t) (N)', 'FontWeight', 'bold');
title('Full timc\_raw.csv Recording: Reference Force & Sensor Capacitance', 'FontWeight', 'bold');

subplot(2,1,2);
plot(t, y, 'b-', 'LineWidth', 1.0); hold on;
xline(5360*Ts, 'g--');
xline(6246*Ts, 'r--');
xline(7164*Ts, 'r--');
grid on; box on; xlim([0, t(end)]);
xlabel('Time (s)', 'FontWeight', 'bold');
ylabel('Capacitance y(t) (pF)', 'FontWeight', 'bold');
