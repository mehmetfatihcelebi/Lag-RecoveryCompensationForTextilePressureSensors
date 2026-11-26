%% ========================================================================
%  TEST A2 INFLATION: 2p0z vs 1p0z (SINGLE-POLE CHECK + INVERSE FILTER)
%  ========================================================================
clear; clc; close all;

load('identified_benchmarks.mat');
opt = tfestOptions('Display', 'off', 'EnforceStability', true, 'InitialCondition', 'estimate');

% 1p0z aday modelleri (Raw ve Filtered Inflate)
sys_A2_inf_1p0z      = tfest(data_A2_inf_id,      1, 0, opt);
sys_A2_inf_filt_1p0z = tfest(data_A2_inf_filt_id, 1, 0, opt);

fprintf('=== A2 INFLATION: 2p0z vs 1p0z COMPARISON ===\n\n');
inspect_a2_1p0z('A2-Raw Inf (2p0z)',  sys_A2_inf,           data_A2_inf_id,      data_A2_inf_val,      14.0);
inspect_a2_1p0z('A2-Raw Inf (1p0z)',  sys_A2_inf_1p0z,      data_A2_inf_id,      data_A2_inf_val,       5.0);
inspect_a2_1p0z('A2-Filt Inf (2p0z)', sys_A2_inf_filt,      data_A2_inf_filt_id, data_A2_inf_filt_val, 14.0);
inspect_a2_1p0z('A2-Filt Inf (1p0z)', sys_A2_inf_filt_1p0z, data_A2_inf_filt_id, data_A2_inf_filt_val,  5.0);

figure('Name', 'A2 Inflation: 2p0z vs 1p0z Force Reconstruction (VAL)', 'Color', 'w', 'Position', [80 100 1050 450]);
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
plot_compare_1p0z(data_A2_inf_val, sys_A2_inf, sys_A2_inf_1p0z, 14.0, 5.0, '(a) A2-Raw Inflation (VAL)');

nexttile;
plot_compare_1p0z(data_A2_inf_filt_val, sys_A2_inf_filt, sys_A2_inf_filt_1p0z, 14.0, 5.0, '(b) A2-Filt Inflation (VAL)');

function inspect_a2_1p0z(lbl, sys, d_id, d_val, tau_f)
    [~, fit_id]  = compare(d_id, sys);
    [~, fit_val] = compare(d_val, sys);
    p = pole(sys);
    tau = -1 ./ real(p);
    K_dc = dcgain(sys);

    [num, den] = tfdata(sys, 'v');
    num = num(find(abs(num) > 1e-12, 1, 'first'):end);
    den = den(find(abs(den) > 1e-12, 1, 'first'):end);
    r = (numel(den) - 1) - (numel(num) - 1);

    poly_F = 1;
    for k = 1:r, poly_F = conv(poly_F, [tau_f, 1]); end
    H_d = c2d(tf(den, conv(num, poly_F)), d_val.Ts, 'tustin');
    [bd, ad] = tfdata(H_d, 'v');
    bd = bd / ad(1); ad = ad / ad(1);

    u_true = d_val.u;
    y_meas = d_val.y;
    u_stat = y_meas / K_dc;
    y0     = y_meas(1);
    u_comp = filter(bd, ad, y_meas - y0) + dcgain(H_d) * y0;

    t = (0:numel(y_meas)-1)' * d_val.Ts;
    idx = t >= min(2*tau_f, 0.15*t(end));
    rmse_st = sqrt(mean((u_true(idx) - u_stat(idx)).^2));
    rmse_cp = sqrt(mean((u_true(idx) - u_comp(idx)).^2));

    fprintf('%-20s | ID: %5.1f%% | VAL: %5.1f%% | r=%d | Kdc=%.3f | tau_f=%.1fs | tau: [%s]s\n', ...
        lbl, fit_id, fit_val, r, K_dc, tau_f, strtrim(num2str(tau', '%.2f ')));
    fprintf('   Force RMSE (VAL): Static %.3f N -> InvFilter %.3f N\n', rmse_st, rmse_cp);
end

function plot_compare_1p0z(d_val, sys2, sys1, tauf2, tauf1, ttl)
    t = (0:numel(d_val.y)-1)' * d_val.Ts;
    u_true = d_val.u;
    u_stat = d_val.y / dcgain(sys2);
    u_c2   = run_inv_1p0z(d_val.y, d_val.Ts, sys2, tauf2);
    u_c1   = run_inv_1p0z(d_val.y, d_val.Ts, sys1, tauf1);

    plot(t, u_true, 'k-', 'LineWidth', 1.6); hold on;
    plot(t, u_stat, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.3);
    plot(t, u_c2, '-', 'Color', [0.76 0.14 0.22], 'LineWidth', 1.5);
    plot(t, u_c1, '-', 'Color', [0.04 0.52 0.34], 'LineWidth', 1.7);
    grid on; box on; xlim([t(1), t(end)]);
    xlabel('Time (s)', 'FontWeight', 'bold'); ylabel('Force u(t) (N)', 'FontWeight', 'bold');
    title(ttl, 'FontWeight', 'bold');
    legend('True Force', 'Static (y/K_{dc})', '2p0z Inv.', '1p0z Inv.', 'Location', 'best');
end

function u_hat = run_inv_1p0z(y, Ts, sys, tau_f)
    [num, den] = tfdata(sys, 'v');
    num = num(find(abs(num) > 1e-12, 1, 'first'):end);
    den = den(find(abs(den) > 1e-12, 1, 'first'):end);
    r = (numel(den) - 1) - (numel(num) - 1);
    poly_F = 1;
    for k = 1:r, poly_F = conv(poly_F, [tau_f, 1]); end
    H_d = c2d(tf(den, conv(num, poly_F)), Ts, 'tustin');
    [bd, ad] = tfdata(H_d, 'v');
    bd = bd / ad(1); ad = ad / ad(1);
    y0 = y(1);
    u_hat = filter(bd, ad, y - y0) + dcgain(H_d) * y0;
end
