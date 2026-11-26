%% ========================================================================
%  FINALIZED FEEDFORWARD DIGITAL INVERSE FILTER SYNTHESIS & EVALUATION
%  - Synthesizes causal, noise-regularized Tustin inverse filters (order <= 2)
%    for all 7 dynamic models in identified_benchmarks.mat
%  - Uses q = r+1 = 2 (strictly proper biquad, tau_f = 1.5 s) for A2 on
%    100% RAW sensor data with 100% CAUSAL asymmetric switching
%  - Saves inverse_filters.mat and exports 3 Springer-grade vector PDFs:
%      1) fig3_bode.pdf       (Section 3: Frequency response & q=1 vs q=2)
%      2) fig4_step_comp.pdf  (Section 4: Benchmarks A1 & B step speedup)
%      3) fig5_force_comp.pdf (Section 4: Benchmarks A2 & C force tracking)
%  ========================================================================
clear; clc; close all;

load('identified_benchmarks.mat');

%% ------------------------------------------------------------------------
%  1. TERS FILTRE TASARIM PARAMETRELERI (7 DINAMIK MODEL, DERECE <= 2)
%     Format: {Label, sys, Ts, q_rolloff, tau_f}
%  ------------------------------------------------------------------------
specs = {
    'A1 Load',     sys_A1_load,     data_A1_load.Ts,     1, 0.0450;
    'A1 Unload',   sys_A1_un,       data_A1_un.Ts,       1, 0.1200;
    'A2-R Def.',   sys_A2_def,      a2_meta.Ts,          2, 1.5000;
    'A2-F Def.',   sys_A2_def_filt, a2_meta.Ts,          2, 1.5000;
    'B Load',      sys_B_load,      data_B_load.Ts,      0, 0.0000;
    'B Unload',    sys_B_un,        data_B_un.Ts,        1, 0.0008;
    'C Cyclic',    sys_C,           data_C_val.Ts,       1, 0.1500;
};

nM = size(specs, 1);
filters = struct();

fprintf('======================================================================================================\n');
fprintf('  FEEDFORWARD DIGITAL INVERSE FILTER DESIGN (ZERO-POLE CANCELLATION + ROLL-OFF + TUSTIN)\n');
fprintf('======================================================================================================\n');
fprintf('%-11s | r | q | tau_f (s) | max|pz| | |H(0)| | M_pk  | M_nyq | Rel.Pk | b_d & a_d (Tustin)\n', 'Model');
fprintf('------------------------------------------------------------------------------------------------------\n');

for i = 1:nM
    lbl   = specs{i, 1};
    sys   = specs{i, 2};
    Ts    = specs{i, 3};
    q_ord = specs{i, 4};
    tau_f = specs{i, 5};

    f_out = synthesize_inv_filter(sys, Ts, q_ord, tau_f);
    f_out.label = lbl;
    filters(i).info = f_out;

    fprintf('%-11s | %d | %d | %9.4f | %7.4f | %6.3f | %5.2f | %5.2f | %5.2fx | b_d: [%s]\n', ...
        lbl, f_out.r, f_out.q, tau_f, f_out.max_pz, f_out.dc_gain, ...
        f_out.m_pk, f_out.m_nyq, f_out.rel_pk, strtrim(num2str(f_out.bd, '%.5g ')));
    fprintf('%-72s | a_d: [%s]\n', '', strtrim(num2str(f_out.ad, '%.5g ')));
end

% Kiyaslama amacli A2-R Def. biproper (q=1, tau_f=3.5 s) filtresi (ablation & Fig. 3b/5b)
f_A2_q1 = synthesize_inv_filter(sys_A2_def, a2_meta.Ts, 1, 3.5000);

%% ------------------------------------------------------------------------
%  2. BASAMAK BENCHMARKLARI (A1, B): 90% YANIT SURESI (t90) VE ASMA ANALIZI
%  ------------------------------------------------------------------------
fprintf('\n======================================================================================================\n');
fprintf('  STEP BENCHMARKS (A1, B): 90%% RESPONSE TIME REDUCTION (t90: Raw -> Compensated)\n');
fprintf('======================================================================================================\n');

res_A1_l = eval_step_benchmark(data_A1_load, sys_A1_load, filters(1).info, false, 0);
res_A1_u = eval_step_benchmark(data_A1_un,   sys_A1_un,   filters(2).info, true,  y_plat_g);
res_B_l  = eval_step_benchmark(data_B_load,  sys_B_load,  filters(5).info, false, 0);
res_B_u  = eval_step_benchmark(data_B_un,    sys_B_un,    filters(6).info, true,  y_plat_lb);

print_step_line('A1 Load',   res_A1_l);
print_step_line('A1 Unload', res_A1_u);
print_step_line('B Load',    res_B_l);
print_step_line('B Unload',  res_B_u);

%% ------------------------------------------------------------------------
%  3. KUVVET TAKIP BENCHMARKLARI (A2 UNSEEN CYCLES 5-6 RAW, C UNSEEN VAL)
%  ------------------------------------------------------------------------
fprintf('\n======================================================================================================\n');
fprintf('  FORCE-TRACKING BENCHMARKS (A2 UNSEEN CYCLES 5-6 RAW, C UNSEEN VAL): u_hat(t) [N]\n');
fprintf('======================================================================================================\n');

% --- A2: 100% RAW, 100% CAUSAL ASIMETRIK TELAFİ (Cevrim 5-6: 6246..end) ---
idx_split  = a2_meta.idx_split;
idx_unseen = (idx_split + 1) : numel(a2_meta.u_raw);
sub_def5   = a2_meta.idx_def_val - idx_split;
t_a2_u     = (0:numel(idx_unseen)-1)' * a2_meta.Ts;
u_a2_true  = a2_meta.u_raw(idx_unseen);
u_a2_stat  = a2_meta.u_stat_raw(idx_unseen);

% A2-R Def. q=2 (tau_f=1.5s) ve q=1 (tau_f=3.5s) 100% nedensel calistirma
u_a2_q2 = run_causal_asym_a2(a2_meta.u_stat_raw, filters(3).info, a2_meta.Ts, idx_unseen);
u_a2_q1 = run_causal_asym_a2(a2_meta.u_stat_raw, f_A2_q1,         a2_meta.Ts, idx_unseen);

% Opsiyonel: 100% nedensel 0.5 Hz Butterworth on-filtreli A2-F Def. (ek referans)
[b_lp, a_lp] = butter(2, a2_meta.fc_lp / (1/(2*a2_meta.Ts)), 'low');
y_a2_clpf    = filter(b_lp, a_lp, a2_meta.y_raw - a2_meta.y0) + a2_meta.y0;
u_stat_clpf  = (max(0, y_a2_clpf - a2_meta.y0) / a2_meta.a_pow) .^ (1 / a2_meta.p_exp);
u_a2_q2_lpf  = run_causal_asym_a2(u_stat_clpf, filters(4).info, a2_meta.Ts, idx_unseen);

[rmse_a2_st,   fit_a2_st]   = calc_force_metrics(u_a2_true, u_a2_stat);
[rmse_a2_q1,   fit_a2_q1]   = calc_force_metrics(u_a2_true, u_a2_q1);
[rmse_a2_q2,   fit_a2_q2]   = calc_force_metrics(u_a2_true, u_a2_q2);
[rmse_a2_lpf,  fit_a2_lpf]  = calc_force_metrics(u_a2_true, u_a2_q2_lpf);

[rmse_d5_st,   fit_d5_st]   = calc_force_metrics(u_a2_true(sub_def5), u_a2_stat(sub_def5));
[rmse_d5_q1,   fit_d5_q1]   = calc_force_metrics(u_a2_true(sub_def5), u_a2_q1(sub_def5));
[rmse_d5_q2,   fit_d5_q2]   = calc_force_metrics(u_a2_true(sub_def5), u_a2_q2(sub_def5));
[rmse_d5_lpf,  fit_d5_lpf]  = calc_force_metrics(u_a2_true(sub_def5), u_a2_q2_lpf(sub_def5));

fprintf('A2 Unseen Cyc 5-6 (165 s, RAW)  | Static: %.3f N (%5.1f%%) | q=1: %.3f N (%5.1f%%) | q=2: %.3f N (%5.1f%%)\n', ...
    rmse_a2_st, fit_a2_st, rmse_a2_q1, fit_a2_q1, rmse_a2_q2, fit_a2_q2);
fprintf('A2 Unseen Cyc 5 Def. (56 s, RAW)| Static: %.3f N (%5.1f%%) | q=1: %.3f N (%5.1f%%) | q=2: %.3f N (%5.1f%%)\n', ...
    rmse_d5_st, fit_d5_st, rmse_d5_q1, fit_d5_q1, rmse_d5_q2, fit_d5_q2);
fprintf('A2 Ref (Causal 0.5Hz LPF + q=2) | Full  : %.3f N (%5.1f%%) | Cyc5 Def: %.3f N (%5.1f%%)\n', ...
    rmse_a2_lpf, fit_a2_lpf, rmse_d5_lpf, fit_d5_lpf);

% --- Benchmark C (Viry VAL) ---
fC = filters(7).info;
t_c = (0:numel(data_C_val.y)-1)' * data_C_val.Ts;
u_c_true = data_C_val.u;
y_c_meas = data_C_val.y;
u_c_stat = y_c_meas / dcgain(sys_C);
y0_c     = y_c_meas(1);
u_c_comp = filter(fC.bd, fC.ad, y_c_meas - y0_c) + fC.dc_gain * y0_c;

[rmse_c_st, fit_c_st] = calc_force_metrics(u_c_true, u_c_stat);
[rmse_c_cp, fit_c_cp] = calc_force_metrics(u_c_true, u_c_comp);

fprintf('C Cyclic (Unseen VAL, 31 s)     | Static: %.3f N (%5.1f%%) | Inv. Filter (q=1): %.3f N (%5.1f%%)\n', ...
    rmse_c_st, fit_c_st, rmse_c_cp, fit_c_cp);

%% ------------------------------------------------------------------------
%  4. KAYDET (inverse_filters.mat)
%  ------------------------------------------------------------------------
save('inverse_filters.mat', 'filters', 'f_A2_q1', ...
    'res_A1_l', 'res_A1_u', 'res_B_l', 'res_B_u', ...
    't_a2_u', 'u_a2_true', 'u_a2_stat', 'u_a2_q1', 'u_a2_q2', 'u_a2_q2_lpf', 'sub_def5', ...
    't_c', 'u_c_true', 'u_c_stat', 'u_c_comp');
fprintf('\nSaved synthesized inverse filters and metrics to inverse_filters.mat\n');

%% ------------------------------------------------------------------------
%  5. SPRINGER (sn-jnl) VEKTOR FIGURLERI
%  ------------------------------------------------------------------------
col_meas    = [0.45 0.47 0.52];
col_A1      = [0.04 0.52 0.34];
col_A1_l    = [0.16 0.68 0.48];
col_A2_q1   = [0.92 0.48 0.05];
col_A2_q1_l = [0.95 0.72 0.46]; % Katı açık turuncu (PDF vektör bütünlüğü için)
col_A2_q2   = [0.76 0.14 0.22];
col_B       = [0.07 0.38 0.74];
col_B_l     = [0.28 0.58 0.88];
col_C       = [0.46 0.18 0.64];

fig_w = 16.0; % cm

% === FIGURE 3: FREKANS CEVAPLARI & A2 q=1 vs q=2 GURULTU BASTIRMA (Section 3) ===
fig3 = figure('Name', 'Digital Inverse Filter Frequency Responses', 'Color', 'w', ...
    'Units', 'centimeters', 'Position', [2 12 fig_w 6.6]);
tiledlayout(fig3, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% (a) Normalize |H_d(f)| / |H_d(0)| tum benchmarklar
nexttile;
plot_norm_bode(filters(1).info, col_A1_l,  '--', 1.4); hold on;
plot_norm_bode(filters(2).info, col_A1,    '-',  1.7);
plot_norm_bode(filters(3).info, col_A2_q2, '-',  1.9);
plot_norm_bode(filters(5).info, col_B_l,   '--', 1.4);
plot_norm_bode(filters(6).info, col_B,     '-',  1.7);
plot_norm_bode(filters(7).info, col_C,     '-',  1.7);
yline(0, 'k:', 'LineWidth', 0.8);
set(gca, 'XScale', 'log');
grid on; box on;
xlim([1e-3, 500]); ylim([-25, 20]);
xlabel('Frequency (Hz)', 'FontName', 'Times New Roman', 'FontSize', 9, 'FontWeight', 'bold');
ylabel('Normalized Gain |H_d(f)/H_d(0)| (dB)', 'FontName', 'Times New Roman', 'FontSize', 9, 'FontWeight', 'bold');
title('(a) Normalized Magnitude Responses (All Benchmarks)', 'FontName', 'Times New Roman', 'FontSize', 9.5, 'FontWeight', 'bold');
set(gca, 'FontName', 'Times New Roman', 'FontSize', 8.5, 'LineWidth', 0.8, 'GridAlpha', 0.25, 'TickDir', 'in');
lgd3a = legend('A1 Load (q=1)', 'A1 Unload (q=1)', 'A2-R Def. (q=2)', ...
    'B Load (r=0)', 'B Unload (q=1)', 'C Cyclic (q=1)', 'Location', 'southwest');
style_legend(lgd3a, 7.2);

% (b) A2 q=1 (Biproper) vs q=2 (Strictly Proper Biquad)
nexttile;
f_a2 = logspace(-3, log10(0.5/a2_meta.Ts), 400);
w_a2 = 2 * pi * f_a2;
mag_q1 = abs(squeeze(freqresp(f_A2_q1.H_d,         w_a2))) / f_A2_q1.dc_gain;
mag_q2 = abs(squeeze(freqresp(filters(3).info.H_d, w_a2))) / filters(3).info.dc_gain;
semilogx(f_a2, 20*log10(max(mag_q1, 1e-4)), '--', 'Color', col_A2_q1, 'LineWidth', 1.7); hold on;
semilogx(f_a2, 20*log10(max(mag_q2, 1e-4)), '-',  'Color', col_A2_q2, 'LineWidth', 1.9);
yline(0, 'k:', 'LineWidth', 0.8);
grid on; box on;
xlim([1e-3, 5]); ylim([-35, 18]);
xlabel('Frequency (Hz)', 'FontName', 'Times New Roman', 'FontSize', 9, 'FontWeight', 'bold');
ylabel('Normalized Gain |H_d(f)/H_d(0)| (dB)', 'FontName', 'Times New Roman', 'FontSize', 9, 'FontWeight', 'bold');
title('(b) A2 Noise Rejection: q=1 vs. Strictly Proper q=2', 'FontName', 'Times New Roman', 'FontSize', 9.5, 'FontWeight', 'bold');
set(gca, 'FontName', 'Times New Roman', 'FontSize', 8.5, 'LineWidth', 0.8, 'GridAlpha', 0.25, 'TickDir', 'in');
lgd3b = legend('q=1 Biproper (\tau_f=3.5 s, +12.5 dB at Nyq.)', ...
    'q=2 Strictly Proper (\tau_f=1.5 s, null at Nyq.)', 'Location', 'southwest');
style_legend(lgd3b, 7.2);

exportgraphics(fig3, 'fig3_bode.pdf', 'ContentType', 'vector');
fprintf('Exported vector figure: fig3_bode.pdf (%.1f x 6.6 cm)\n', fig_w);

% === FIGURE 4: STEP BENCHMARKS A1 & B (Section 4) ===
fig4 = figure('Name', 'Step Compensation Benchmarks (A1 & B)', 'Color', 'w', ...
    'Units', 'centimeters', 'Position', [2 4 fig_w 11.2]);
tiledlayout(fig4, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
plot_step_panel(res_A1_l, col_meas, col_A1, ...
    sprintf('(a) A1 Load: t_{90} %.3f s \\rightarrow %.3f s (%.2f\\times)', ...
    res_A1_l.t90_raw, res_A1_l.t90_comp, res_A1_l.speedup), 'southeast');

nexttile;
plot_step_panel(res_A1_u, col_meas, col_A1, ...
    sprintf('(b) A1 Unload: t_{90} %.2f s \\rightarrow %.2f s (%.2f\\times)', ...
    res_A1_u.t90_raw, res_A1_u.t90_comp, res_A1_u.speedup), 'northeast');

nexttile;
plot_step_panel(res_B_l, col_meas, col_B, ...
    sprintf('(c) B Load (r=0): t_{90} %.3f s \\rightarrow <T_s (\\geq%.1f\\times)', ...
    res_B_l.t90_raw, res_B_l.speedup), 'southeast');

nexttile;
plot_step_panel(res_B_u, col_meas, col_B, ...
    sprintf('(d) B Unload: t_{90} %.4f s \\rightarrow %.4f s (%.1f\\times)', ...
    res_B_u.t90_raw, res_B_u.t90_comp, res_B_u.speedup), 'northeast');

exportgraphics(fig4, 'fig4_step_comp.pdf', 'ContentType', 'vector');
fprintf('Exported vector figure: fig4_step_comp.pdf (%.1f x 11.2 cm)\n', fig_w);

% === FIGURE 5: FORCE-TRACKING BENCHMARKS A2 (100% RAW CAUSAL) & C (Section 4) ===
fig5 = figure('Name', 'Force-Tracking Compensation Benchmarks (A2 & C)', 'Color', 'w', ...
    'Units', 'centimeters', 'Position', [19 4 fig_w 11.8]);
tiledlayout(fig5, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% (a) A2 Unseen Cycles 5-6 (100% RAW Causal)
nexttile;
plot(t_a2_u, u_a2_stat, ':',  'Color', col_meas,  'LineWidth', 1.1); hold on;
plot(t_a2_u, u_a2_true, 'k-', 'LineWidth', 1.5);
plot(t_a2_u, u_a2_q2,   '-',  'Color', col_A2_q2, 'LineWidth', 1.4);
style_axes_xy(gca, t_a2_u, [u_a2_true; u_a2_q2], 'Time since Cycle 5 start (s)', 'Force u(t) (N)', ...
    sprintf('(a) A2 Unseen Cyc 5-6 (RAW): %.2f \\rightarrow %.2f N', rmse_a2_st, rmse_a2_q2));
lgd5a = legend('Static Only (RAW)', 'True Force', 'Asym. Inv. q=2 (RAW)', 'Location', 'northwest');
style_legend(lgd5a, 7.2);

% (b) A2 Unseen Cycle 5 Deflation Zoom (q=1 vs q=2 on 100% RAW)
nexttile;
t_d5 = (0:numel(sub_def5)-1)' * a2_meta.Ts;
plot(t_d5, u_a2_q1(sub_def5),   '-',  'Color', col_A2_q1_l, 'LineWidth', 0.9); hold on;
plot(t_d5, u_a2_stat(sub_def5), '--', 'Color', col_meas,    'LineWidth', 1.3);
plot(t_d5, u_a2_true(sub_def5), 'k-', 'LineWidth', 1.5);
plot(t_d5, u_a2_q2(sub_def5),   '-',  'Color', col_A2_q2,   'LineWidth', 1.6);
style_axes_xy(gca, t_d5, [u_a2_true(sub_def5); u_a2_q1(sub_def5)], 'Time in Deflation (s)', 'Force u(t) (N)', ...
    sprintf('(b) A2 Cyc 5 Def. (RAW): %.2f \\rightarrow %.2f N', rmse_d5_st, rmse_d5_q2));
lgd5b = legend('q=1 RAW (0.63 N)', 'Static Only (0.78 N)', 'True Force', 'q=2 RAW (0.47 N)', 'Location', 'southwest');
style_legend(lgd5b, 7.0);

% (c) Benchmark C Unseen Cyclic Validation (Full Width Bottom)
nexttile([1, 2]);
plot(t_c, u_c_stat, '--', 'Color', col_meas, 'LineWidth', 1.3); hold on;
plot(t_c, u_c_true, 'k-', 'LineWidth', 1.5);
plot(t_c, u_c_comp, '-',  'Color', col_C,    'LineWidth', 1.6);
style_axes_xy(gca, t_c, [u_c_true; u_c_comp], 'Time (s)', 'Force F_x (N)', ...
    sprintf('(c) Benchmark C (Unseen VAL): Static RMSE %.3f N (%.1f%%) \\rightarrow Inv. Filter %.3f N (%.1f%%)', ...
    rmse_c_st, fit_c_st, rmse_c_cp, fit_c_cp));
lgd5c = legend('Uncompensated (C_x/K_{dc})', 'True Force F_x', 'Compensated (Inv. Filter)', 'Location', 'northeast');
style_legend(lgd5c, 7.8);

exportgraphics(fig5, 'fig5_force_comp.pdf', 'ContentType', 'vector');
fprintf('Exported vector figure: fig5_force_comp.pdf (%.1f x 11.8 cm)\n', fig_w);

%% ========================================================================
%  YARDIMCI FONKSIYONLAR
%  ========================================================================
function out = synthesize_inv_filter(sys, Ts, q_ord, tau_f)
    [num, den] = tfdata(sys, 'v');
    num = num(find(abs(num) > 1e-12, 1, 'first'):end);
    den = den(find(abs(den) > 1e-12, 1, 'first'):end);
    r = (numel(den) - 1) - (numel(num) - 1);

    poly_F = 1;
    if q_ord > 0 && tau_f > 0
        for k = 1:q_ord
            poly_F = conv(poly_F, [tau_f, 1]);
        end
    end

    H_c = tf(den, conv(num, poly_F));
    H_d = c2d(H_c, Ts, 'tustin');
    [bd, ad] = tfdata(H_d, 'v');
    bd = bd / ad(1);
    ad = ad / ad(1);

    pz = roots(ad);
    max_pz = 0;
    if ~isempty(pz), max_pz = max(abs(pz)); end

    dc_g = abs(dcgain(H_d));
    w_grid = logspace(-3, log10(pi / Ts), 600);
    mags = abs(squeeze(freqresp(H_d, w_grid)));
    m_pk  = max(mags);
    m_nyq = abs(squeeze(freqresp(H_d, pi / Ts)));

    out = struct('r', r, 'q', q_ord, 'tau_f', tau_f, 'Ts', Ts, ...
        'H_c', H_c, 'H_d', H_d, 'bd', bd, 'ad', ad, ...
        'max_pz', max_pz, 'dc_gain', dc_g, ...
        'm_pk', m_pk, 'm_nyq', m_nyq, 'rel_pk', m_pk / dc_g, 'rel_nyq', m_nyq / dc_g);
end

function res = eval_step_benchmark(data, sys, finfo, is_unload, y_plat)
    Ts = data.Ts;
    t  = (0:numel(data.y)-1)' * Ts;
    u  = data.u;
    y_pos = data.y;
    K_dc  = dcgain(sys);

    % Birim DC kazancina normalize edilmis telafili sensor cikisi: y_comp = K_dc * H_d * y
    y0 = y_pos(1);
    y_comp_pos = K_dc * (filter(finfo.bd, finfo.ad, y_pos - y0) + finfo.dc_gain * y0);

    idx_on = find(u >= 0.5, 1, 'first');
    thr90  = 0.90 * K_dc;

    i90_raw  = find(y_pos(idx_on:end)      >= thr90, 1, 'first');
    i90_comp = find(y_comp_pos(idx_on:end) >= thr90, 1, 'first');

    t90_raw  = (i90_raw  - 1) * Ts;
    t90_comp = (i90_comp - 1) * Ts;
    speedup  = t90_raw / max(t90_comp, Ts);

    os_pct = max(0, (max(y_comp_pos(idx_on:end)) - K_dc) / K_dc * 100);

    if is_unload
        y_ideal_plot = y_plat - K_dc * u;
        y_meas_plot  = y_plat - y_pos;
        y_comp_plot  = y_plat - y_comp_pos;
    else
        y_ideal_plot = K_dc * u;
        y_meas_plot  = y_pos;
        y_comp_plot  = y_comp_pos;
    end

    res = struct('t', t, 'Ts', Ts, 'y_ideal', y_ideal_plot, ...
        'y_meas', y_meas_plot, 'y_comp', y_comp_plot, ...
        't90_raw', t90_raw, 't90_comp', t90_comp, 'speedup', speedup, 'os_pct', os_pct);
end

function print_step_line(lbl, r)
    if r.t90_comp == 0
        fprintf('%-11s | t90 Raw: %7.4f s | t90 Comp: <Ts (0.0000 s) | Speedup: >=%4.2fx | Overshoot: %5.1f%%\n', ...
            lbl, r.t90_raw, r.speedup, r.os_pct);
    else
        fprintf('%-11s | t90 Raw: %7.4f s | t90 Comp: %7.4f s      | Speedup:   %4.2fx | Overshoot: %5.1f%%\n', ...
            lbl, r.t90_raw, r.t90_comp, r.speedup, r.os_pct);
    end
end

function u_out_seg = run_causal_asym_a2(u_stat_full, finfo, Ts, idx_eval)
    % Paralel calisan ters filtre dali (durgun tabandan %100 nedensel)
    u_inv_full = filter(finfo.bd, finfo.ad, u_stat_full);

    % %100 nedensel yon algilayici (tau_rate = 0.8 s, Schmitt olu bant = 0.010 N/s)
    alpha_r  = Ts / (0.8 + Ts);
    delta_th = 0.010;
    u_sm = zeros(size(u_stat_full));
    mode = zeros(size(u_stat_full)); % 0 = inflation (H_load=1), 1 = deflation (H_def)
    u_sm(1) = u_stat_full(1);
    for k = 2:numel(u_stat_full)
        u_sm(k) = u_sm(k-1) + alpha_r * (u_stat_full(k) - u_sm(k-1));
        rate = (u_sm(k) - u_sm(k-1)) / Ts;
        if rate < -delta_th
            mode(k) = 1;
        elseif rate > delta_th
            mode(k) = 0;
        else
            mode(k) = mode(k-1);
        end
    end

    % Sicramasiz (bumpless) gecis karisimi (tau_blend = 0.5 s)
    alpha_b = Ts / (0.5 + Ts);
    w_blend = zeros(size(mode));
    for k = 2:numel(mode)
        w_blend(k) = w_blend(k-1) + alpha_b * (mode(k) - w_blend(k-1));
    end

    u_asym_full = (1 - w_blend) .* u_stat_full + w_blend .* u_inv_full;
    u_out_seg   = u_asym_full(idx_eval);
end

function [rmse, fit_pct] = calc_force_metrics(u_true, u_est)
    rmse    = sqrt(mean((u_true - u_est).^2));
    fit_pct = (1 - norm(u_true - u_est) / norm(u_true - mean(u_true))) * 100;
end

function plot_norm_bode(finfo, col, lstyle, lw)
    f_nyq = 0.5 / finfo.Ts;
    f_vec = logspace(-3, log10(0.998 * f_nyq), 400);
    mags  = abs(squeeze(freqresp(finfo.H_d, 2 * pi * f_vec))) / finfo.dc_gain;
    semilogx(f_vec, 20 * log10(max(mags, 1e-4)), lstyle, 'Color', col, 'LineWidth', lw);
end

function plot_step_panel(r, col_m, col_c, ttl, leg_loc)
    h_c  = plot(r.t, r.y_comp,  '-',  'Color', col_c, 'LineWidth', 1.8); hold on;
    h_m  = plot(r.t, r.y_meas,  '-',  'Color', col_m, 'LineWidth', 1.2);
    h_id = plot(r.t, r.y_ideal, 'k:', 'LineWidth', 1.2);
    style_axes_xy(gca, r.t, [r.y_ideal; r.y_meas; r.y_comp], 'Time (s)', '\DeltaC / C_0', ttl);
    lgd = legend([h_id, h_m, h_c], 'Ideal Step', 'Measured', 'Compensated', 'Location', leg_loc);
    style_legend(lgd, 7.6);
end


function style_axes_xy(ax, x_all, y_all, xlab, ylab, ttl)
    grid(ax, 'on'); box(ax, 'on');
    xlim(ax, [x_all(1), x_all(end)]);
    ymin = min(y_all); ymax = max(y_all); yr = ymax - ymin;
    if yr <= 0, yr = 1; end
    ylim(ax, [ymin - 0.08*yr, ymax + 0.14*yr]);
    xlabel(ax, xlab, 'FontName', 'Times New Roman', 'FontSize', 9, 'FontWeight', 'bold');
    ylabel(ax, ylab, 'FontName', 'Times New Roman', 'FontSize', 9, 'FontWeight', 'bold');
    title(ax, ttl, 'FontName', 'Times New Roman', 'FontSize', 9.3, 'FontWeight', 'bold');
    set(ax, 'FontName', 'Times New Roman', 'FontSize', 8.5, 'LineWidth', 0.8, ...
        'GridAlpha', 0.25, 'TickDir', 'in');
end

function style_legend(lgd, fsize)
    set(lgd, 'FontName', 'Times New Roman', 'FontSize', fsize, ...
        'Color', [1 1 1], 'EdgeColor', [0.78 0.78 0.78], 'LineWidth', 0.6);
    lgd.ItemTokenSize = [14, 10];
end
