%% ========================================================================
%  FINALIZED HYBRID SYSTEM IDENTIFICATION FOR BENCHMARK SENSORS
%  A1 (Gumus), A2 (Celebi: No-Leakage Wiener + Unilateral Deflation),
%  B (Lee), C (Viry)
%  Exports Publication-Grade Vector PDFs for Springer (sn-jnl):
%    1) fig_a2_wiener.pdf  (A2 Static Calibration & Multi-Cycle Asymmetry)
%    2) fig1_load.pdf      (All 4 Benchmarks: Loading / Inflation & Cyclic ID)
%    3) fig2_unload.pdf    (All 4 Benchmarks: Unloading / Deflation & Cyclic VAL)
%  ========================================================================
clear; clc; close all;

opt = tfestOptions('Display', 'off', 'EnforceStability', true, 'InitialCondition', 'estimate');

fprintf('=====================================================================================\n');
fprintf('  FINALIZED MINIMUM-PHASE TRANSFER FUNCTIONS (7 DYNAMIC MODELS + A2 WIENER STATIC)\n');
fprintf('=====================================================================================\n\n');

%% ------------------------------------------------------------------------
%  [A1] GUMUS ET AL. (2022) - Fig. 4(b) (Ts = 0.02 s, 50 Hz)
%  Input: unit step (100 g / 4.35 kPa) | Output: DeltaC / C0 (dimensionless)
%  ------------------------------------------------------------------------
[t_g, y_g] = read_wpd_csv('gumus2022_fig4b.csv');
Ts_g = 0.02;
t_g_uni = (0 : Ts_g : floor(max(t_g)/Ts_g)*Ts_g)';
y_g_uni = interp1(t_g, y_g, t_g_uni, 'pchip');
y_g_zero = y_g_uni - mean(y_g_uni(t_g_uni < 1.2));

% A1 Load [1p0z]
idx_load = (t_g_uni >= 1.0) & (t_g_uni <= 2.7);
data_A1_load = iddata(y_g_zero(idx_load), double(t_g_uni(idx_load) >= 1.37), Ts_g);
sys_A1_load = tfest(data_A1_load, 1, 0, opt);

% A1 Unload [2p1z]
idx_un = (t_g_uni >= 2.2) & (t_g_uni <= 11.4);
t_gu = t_g_uni(idx_un); y_gu = y_g_zero(idx_un);
y_plat_g = mean(y_gu(t_gu < 2.70));
data_A1_un = iddata(y_plat_g - y_gu, double(t_gu >= 2.74), Ts_g);
sys_A1_un = tfest(data_A1_un, 2, 1, opt);

fprintf('>>> [A1] Gumus et al. (2022) [Output: DeltaC/C0, Input: unit step]\n');
print_final_tf('A1 Load   [1p0z]', sys_A1_load, data_A1_load, []);
print_final_tf('A1 Unload [2p1z]', sys_A1_un,   data_A1_un,   []);
fprintf('\n');

%% ------------------------------------------------------------------------
%  [A2] CELEBI ET AL. (2025) - TIMC Liquid-Gas Phase-Transition Actuator
%  Strict Chronological Split: Cycles 1-4 (ID) -> Unseen Cycles 5-6 (VAL)
%  Step 1: Static power-law calibration DeltaC = a*u^p on Cycles 1-4 RAW loading
%  Step 2: Linearized force u_stat = (DeltaC/a)^(1/p); loading has negligible lag (G=1)
%  Step 3: Unilateral deflation 1p0z model (ID: Cyc 4 -> VAL: Unseen Cyc 5)
%  ------------------------------------------------------------------------
T_timc = readtable('timc_raw.csv');
Ts_t = 0.1;
Fs_t = 1 / Ts_t;
s_a2 = 30; % +3.0 s faz gecis kaydirmasi

u_t_raw = T_timc.Force_raw;
y_t_raw = T_timc.Sensor_raw;
t_a2    = (0:numel(u_t_raw)-1)' * Ts_t;

% Durgun taban (t = 0..150 s, yuksuz bolge -> sifir sizinti)
y0_a2 = mean(y_t_raw(1:1500));

% Offline SysID (A2-Filt) ve yon maskesi icin 0.5 Hz zero-phase LPF
fc_lp = 0.5; % Hz
[b_lp, a_lp] = butter(2, fc_lp / (Fs_t / 2), 'low');
u_t_filt = filtfilt(b_lp, a_lp, u_t_raw);
y_t_filt = filtfilt(b_lp, a_lp, y_t_raw);

% Kesin kronolojik bolme: Cevrim 1-4 (1..6245 ID) | Cevrim 5-6 (6246..end VAL)
idx_split_a2 = 6245;
dC_a2_raw = max(0, y_t_raw - y0_a2);

dC_cal_id = dC_a2_raw(1:idx_split_a2);
u_cal_id  = u_t_raw(1:idx_split_a2);
du_cal_id = gradient(u_t_filt(1:idx_split_a2), Ts_t);
mask_cal_id = (u_cal_id > 0.65) & (du_cal_id > 0.03) & (dC_cal_id > 0.5);

dC_cal_val = dC_a2_raw(idx_split_a2+1:end);
u_cal_val  = u_t_raw(idx_split_a2+1:end);
du_cal_val = gradient(u_t_filt(idx_split_a2+1:end), Ts_t);
mask_cal_val = (u_cal_val > 0.65) & (du_cal_val > 0.03);

% Tum cevrimlerde bosaltma (histerezis gosterimi icin)
du_all_a2 = gradient(u_t_filt, Ts_t);
mask_un_all = (u_t_raw > 0.65) & (du_all_a2 < -0.02);

% Statik kuvvet yasasi kalibrasyonu (YALNIZCA Cevrim 1-4 RAW verisi)
P_pow_a2 = polyfit(log(u_cal_id(mask_cal_id)), log(dC_cal_id(mask_cal_id)), 1);
p_exp_a2 = P_pow_a2(1);
a_pow_a2 = exp(P_pow_a2(2));

r2_cal_id  = 1 - sum((dC_cal_id(mask_cal_id)   - a_pow_a2 * u_cal_id(mask_cal_id).^p_exp_a2).^2) / ...
                 sum((dC_cal_id(mask_cal_id)   - mean(dC_cal_id(mask_cal_id))).^2);
r2_cal_val = 1 - sum((dC_cal_val(mask_cal_val) - a_pow_a2 * u_cal_val(mask_cal_val).^p_exp_a2).^2) / ...
                 sum((dC_cal_val(mask_cal_val) - mean(dC_cal_val(mask_cal_val))).^2);

% Statik ters kalibrasyon -> Dogrusallastirilmis kuvvet olcegi u_stat [N]
u_stat_raw  = (max(0, y_t_raw  - y0_a2) / a_pow_a2) .^ (1 / p_exp_a2);
u_stat_filt = (max(0, y_t_filt - y0_a2) / a_pow_a2) .^ (1 / p_exp_a2);

% Gorulmemis Cevrim 5 Sisme (VAL) - Statik Birim Model (G_load = 1) kontrolu
idx_inf_val = 6246 : 6575;
fit_inf_r = (1 - norm(u_stat_raw(idx_inf_val)  - u_t_raw(idx_inf_val))  / ...
                 norm(u_stat_raw(idx_inf_val)  - mean(u_stat_raw(idx_inf_val))))  * 100;
fit_inf_f = (1 - norm(u_stat_filt(idx_inf_val) - u_t_filt(idx_inf_val)) / ...
                 norm(u_stat_filt(idx_inf_val) - mean(u_stat_filt(idx_inf_val)))) * 100;
rmse_inf_r = sqrt(mean((u_stat_raw(idx_inf_val)  - u_t_raw(idx_inf_val)).^2));
rmse_inf_f = sqrt(mean((u_stat_filt(idx_inf_val) - u_t_filt(idx_inf_val)).^2));

% Tek tarafli sonme (Deflation) pencereleri: ID (Cyc 4) -> VAL (Unseen Cyc 5)
idx_def_id  = (5671 + s_a2) : idx_split_a2; % 5701..6245 (Cevrim 5'e sizinti yok)
idx_def_val = (6575 + s_a2) : 7164;         % 6605..7164 (Tamamen gorulmemis Cevrim 5)

data_A2_def_id  = iddata(u_stat_raw(idx_def_id),  u_t_raw(idx_def_id),  Ts_t);
data_A2_def_val = iddata(u_stat_raw(idx_def_val), u_t_raw(idx_def_val), Ts_t);
sys_A2_def = tfest(data_A2_def_id, 1, 0, opt);

data_A2_def_filt_id  = iddata(u_stat_filt(idx_def_id),  u_t_filt(idx_def_id),  Ts_t);
data_A2_def_filt_val = iddata(u_stat_filt(idx_def_val), u_t_filt(idx_def_val), Ts_t);
sys_A2_def_filt = tfest(data_A2_def_filt_id, 1, 0, opt);

fprintf('>>> [A2] Celebi et al. (2025) - Wiener Static Calibration + Unilateral Deflation [N/N]\n');
fprintf('    Static Power-Law (Cyc 1-4 RAW): y0 = %.3f pF | DeltaC = %.4f * u^(%.4f)\n', ...
    y0_a2, a_pow_a2, p_exp_a2);
fprintf('    Static Calibration R^2        : ID (Cyc 1-4) = %.4f | VAL (Cyc 5-6) = %.4f\n', ...
    r2_cal_id, r2_cal_val);
fprintf('    Unseen Cyc 5 Inflation (G=1)  : Raw Fit = %5.2f%% (RMSE %.3f N) | Filt Fit = %5.2f%% (RMSE %.3f N)\n', ...
    fit_inf_r, rmse_inf_r, fit_inf_f, rmse_inf_f);
print_final_tf('A2-Raw  Deflate [1p0z]', sys_A2_def,      data_A2_def_id,      data_A2_def_val);
print_final_tf('A2-Filt Deflate [1p0z]', sys_A2_def_filt, data_A2_def_filt_id, data_A2_def_filt_val);
fprintf('\n');

a2_meta = struct( ...
    'Ts', Ts_t, 'y0', y0_a2, 'a_pow', a_pow_a2, 'p_exp', p_exp_a2, ...
    'r2_cal_id', r2_cal_id, 'r2_cal_val', r2_cal_val, ...
    'idx_split', idx_split_a2, 'idx_inf_val', idx_inf_val, ...
    'idx_def_id', idx_def_id, 'idx_def_val', idx_def_val, ...
    's_a2', s_a2, 'fc_lp', fc_lp, ...
    'u_raw', u_t_raw, 'y_raw', y_t_raw, ...
    'u_stat_raw', u_stat_raw, 'u_stat_filt', u_stat_filt);

%% ------------------------------------------------------------------------
%  [B] LEE ET AL. (2015) - Fig. S5(a) Load & Fig. S5(b) Unload
%  Input: unit step | Output: DeltaC / C0 (dimensionless)
%  ------------------------------------------------------------------------
[t_la, y_la] = read_wpd_csv('lee2015_figS5a.csv');
Ts_la = 0.1 / 7;
t_la_uni = (t_la(1) : Ts_la : t_la(end))';
y_la_uni = interp1(t_la, y_la, t_la_uni, 'pchip');
data_B_load = iddata(y_la_uni - mean(y_la_uni(t_la_uni < 0.92)), double(t_la_uni >= 0.932), Ts_la);
sys_B_load = tfest(data_B_load, 1, 1, opt);

[t_lb_ms, y_lb] = read_wpd_csv('lee2015_figS5b.csv');
t_lb = t_lb_ms / 1000; Ts_lb = 0.001;
t_lb_uni = (t_lb(1) : Ts_lb : t_lb(end))';
y_lb_uni = interp1(t_lb, y_lb, t_lb_uni, 'pchip');
y_plat_lb = mean(y_lb_uni(t_lb_uni < 0.431));
data_B_un = iddata(y_plat_lb - y_lb_uni, double(t_lb_uni >= 0.433), Ts_lb);
sys_B_un = tfest(data_B_un, 1, 0, opt);

fprintf('>>> [B] Lee et al. (2015) [Output: DeltaC/C0, Input: unit step]\n');
print_final_tf('B Load S5a   [1p1z]', sys_B_load, data_B_load, []);
print_final_tf('B Unload S5b [1p0z]', sys_B_un,   data_B_un,   []);
fprintf('\n');

%% ------------------------------------------------------------------------
%  [C] VIRY ET AL. (2014) - Fig. 2(f) (Ts = 0.1 s, 10 Hz)
%  Input: Tangential force Fx [N] | Output: Normalized Cap. Variation (C_x)
%  ------------------------------------------------------------------------
[t_fx, y_fx] = read_wpd_csv('viry2014_Fx.csv');
[t_cx, y_cx] = read_wpd_csv('viry2014_Cx.csv');
Ts_v = 0.1;
t_v_uni = (ceil(max(t_fx(1), t_cx(1))/Ts_v)*Ts_v : Ts_v : floor(min(t_fx(end), t_cx(end))/Ts_v)*Ts_v)';
fx_uni = interp1(t_fx, y_fx, t_v_uni, 'pchip');
cx_uni = interp1(t_cx, y_cx, t_v_uni, 'pchip');

idx_v_id  = (t_v_uni >= 5) & (t_v_uni <= 45);
idx_v_val = (t_v_uni > 45) & (t_v_uni <= 76);
data_C_id  = iddata(cx_uni(idx_v_id),  fx_uni(idx_v_id),  Ts_v);
data_C_val = iddata(cx_uni(idx_v_val), fx_uni(idx_v_val), Ts_v);

sys_C = tfest(data_C_id, 2, 1, opt);

fprintf('>>> [C] Viry et al. (2014) [Output: Norm. Cap. Var., Input: Fx in N]\n');
fprintf('    Sanity check -> Fx range: [%.3f, %.3f] N | Cx range: [%.3f, %.3f]\n', ...
    min(fx_uni), max(fx_uni), min(cx_uni), max(cx_uni));
print_final_tf('C Viry [2p1z]', sys_C, data_C_id, data_C_val);
fprintf('\n');

%% ------------------------------------------------------------------------
%  MODELLERI KAYDET
%  ------------------------------------------------------------------------
save('identified_benchmarks.mat', ...
    'sys_A1_load', 'sys_A1_un', ...
    'sys_A2_def', 'sys_A2_def_filt', 'a2_meta', ...
    'sys_B_load', 'sys_B_un', 'sys_C', ...
    'data_A1_load', 'data_A1_un', ...
    'data_A2_def_id', 'data_A2_def_val', 'data_A2_def_filt_id', 'data_A2_def_filt_val', ...
    'y_plat_g', 'y_plat_lb', 's_a2', ...
    'data_B_load', 'data_B_un', 'data_C_id', 'data_C_val');
fprintf('Saved all 7 dynamic models and A2 Wiener metadata to identified_benchmarks.mat\n');

%% ------------------------------------------------------------------------
%  ORTAK RENK PALETI VE SPRINGER (sn-jnl) FIGUR AYARLARI
%  ------------------------------------------------------------------------
col_meas_raw  = [0.45 0.47 0.52]; % Kurşun gri (ölçüm / ham)
col_meas_filt = [0.08 0.11 0.18]; % Koyu kömür (filtreli ölçüm)
col_A1        = [0.04 0.52 0.34]; % Zümrüt yeşili
col_A2_raw    = [0.92 0.48 0.05]; % Parlak kehribar/turuncu
col_A2_filt   = [0.76 0.14 0.22]; % Derin bordo
col_B         = [0.07 0.38 0.74]; % Kobalt mavisi
col_C         = [0.46 0.18 0.64]; % Mor/mürdüm

fig_w = 16.0;  % cm
fig_h = 11.2;  % cm

%% ------------------------------------------------------------------------
%  AYRI FIGUR: BENCHMARK A2 WIENER KARAKTERIZASYONU (1x2)
%  (a) Statik Doyum & Histerezis | (b) 6 Cevrimde Tek Tarafli Sonme Gecikmesi
%  ------------------------------------------------------------------------
fig_a2 = figure('Name', 'Benchmark A2 Wiener Characterization', 'Color', 'w', ...
    'Units', 'centimeters', 'Position', [2 12 fig_w 6.4]);
tiledlayout(fig_a2, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% (a) Static Saturation & Unloading Hysteresis
nexttile;
h_un = plot(u_t_raw(mask_un_all), dC_a2_raw(mask_un_all), '.', ...
    'Color', [0.78 0.80 0.84], 'MarkerSize', 4); hold on;
h_id = plot(u_cal_id(mask_cal_id), dC_cal_id(mask_cal_id), '.', ...
    'Color', col_B, 'MarkerSize', 5);
h_vl = plot(u_cal_val(mask_cal_val), dC_cal_val(mask_cal_val), '.', ...
    'Color', col_A2_raw, 'MarkerSize', 5);
ug = linspace(0.1, 6.0, 250)';
h_ft = plot(ug, a_pow_a2 * (ug .^ p_exp_a2), '-', 'Color', col_A2_filt, 'LineWidth', 1.9);
style_axes(gca, [0; 6.0], [0; 10.6], 'Force u(t) (N)', '\DeltaC (pF)', ...
    '(a) A2 Static Calibration & Hysteresis');
ylim(gca, [0, 10.8]);
lgd = legend([h_id, h_vl, h_un, h_ft], ...
    sprintf('Cyc 1-4 Load ID (R^2=%.3f)', r2_cal_id), ...
    sprintf('Cyc 5-6 Load VAL (R^2=%.3f)', r2_cal_val), ...
    'Unloading (All Cyc.)', ...
    sprintf('%.2f u^{%.3f}', a_pow_a2, p_exp_a2), ...
    'Location', 'southeast');
style_legend(lgd, 7.2);

% (b) Multi-Cycle Linearized Force (Shows Zero Loading Lag & Unilateral Unloading Lag)
nexttile;
idx_show = t_a2 >= 270;
plot(t_a2(idx_show), u_stat_raw(idx_show), '-', 'Color', [0.76 0.78 0.82], 'LineWidth', 0.7); hold on;
h_tr = plot(t_a2(idx_show), u_t_raw(idx_show), 'k-', 'LineWidth', 1.3);
h_st = plot(t_a2(idx_show), u_stat_filt(idx_show), '-', 'Color', col_A2_filt, 'LineWidth', 1.2);
xl = xline(idx_split_a2 * Ts_t, '--', 'ID | VAL', ...
    'Color', [0.25 0.25 0.25], 'LineWidth', 1.0, ...
    'FontName', 'Times New Roman', 'FontSize', 7.5, 'FontWeight', 'bold', ...
    'LabelVerticalAlignment', 'top', 'LabelHorizontalAlignment', 'left');
style_axes(gca, [270; t_a2(end)], [0; 6.0], 'Time (s)', 'Force (N)', ...
    '(b) Linearized Response Across All 6 Cycles');
ylim(gca, [-0.2, 6.4]);
lgd = legend([h_tr, h_st], 'True Force u(t)', 'Static Calib. u_{stat}(t)', 'Location', 'northwest');
style_legend(lgd, 7.5);

exportgraphics(fig_a2, 'fig_a2_wiener.pdf', 'ContentType', 'vector');
fprintf('Exported vector figure: fig_a2_wiener.pdf (%.1f x 6.4 cm)\n', fig_w);

%% ------------------------------------------------------------------------
%  FIGURE 1: YUKLEME / SISME FAZLARI (TAMAMI TIME EKSENINDE) + VIRY ID
%  ------------------------------------------------------------------------
fig1 = figure('Name', 'Loading / Inflation & Cyclic ID', 'Color', 'w', ...
    'Units', 'centimeters', 'Position', [2 4 fig_w fig_h]);
tiledlayout(fig1, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
plot_single_model(data_A1_load, sys_A1_load, col_meas_raw, col_A1, ...
    '\DeltaC / C_0', '(a) Benchmark A1: Loading [1p0z]', 'southeast');

nexttile;
t_inf = (0:numel(idx_inf_val)-1)' * Ts_t;
h1 = plot(t_inf, u_stat_raw(idx_inf_val),  '-', 'Color', col_meas_raw,  'LineWidth', 0.85); hold on;
h2 = plot(t_inf, u_stat_filt(idx_inf_val), '-', 'Color', col_meas_filt, 'LineWidth', 1.3);
h3 = plot(t_inf, u_t_raw(idx_inf_val),     '-', 'Color', col_A2_filt,   'LineWidth', 1.8);
y_all_inf = [u_stat_raw(idx_inf_val); u_t_raw(idx_inf_val)];
style_axes(gca, t_inf, y_all_inf, 'Time (s)', 'Linearized Force u_{stat} (N)', ...
    '(b) Benchmark A2: Inflation [Static G=1] (VAL)');
lgd = legend([h1, h2, h3], ...
    sprintf('Meas. Raw (%.1f%%)', fit_inf_r), ...
    sprintf('Meas. Filt. (%.1f%%)', fit_inf_f), ...
    'Static Model G=1', 'Location', 'southeast');
style_legend(lgd, 7.5);

nexttile;
plot_single_model(data_B_load, sys_B_load, col_meas_raw, col_B, ...
    '\DeltaC / C_0', '(c) Benchmark B: Loading [1p1z]', 'southeast');

nexttile;
plot_single_model(data_C_id, sys_C, col_meas_raw, col_C, ...
    'Norm. Cap. Var.', '(d) Benchmark C: Cyclic [2p1z] (ID)', 'best');

exportgraphics(fig1, 'fig1_load.pdf', 'ContentType', 'vector');
fprintf('Exported vector figure: fig1_load.pdf (%.1f x %.1f cm)\n', fig_w, fig_h);

%% ------------------------------------------------------------------------
%  FIGURE 2: BOSALTMA / SONME FAZLARI (FIZIKSEL AZALAN EKSENDE) + VIRY VAL
%  ------------------------------------------------------------------------
fig2 = figure('Name', 'Unloading / Deflation (Physical Decay) & Cyclic VAL', 'Color', 'w', ...
    'Units', 'centimeters', 'Position', [19 4 fig_w fig_h]);
tiledlayout(fig2, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
plot_unloading_phys(data_A1_un, sys_A1_un, y_plat_g, col_meas_raw, col_A1, ...
    '\DeltaC / C_0', '(a) Benchmark A1: Unloading [2p1z]', 'northeast');

nexttile;
plot_a2_overlay(data_A2_def_val, sys_A2_def, data_A2_def_filt_val, sys_A2_def_filt, ...
    col_meas_raw, col_meas_filt, col_A2_raw, col_A2_filt, ...
    'Linearized Force u_{stat} (N)', '(b) Benchmark A2: Deflation [1p0z] (VAL)', 'northeast');

nexttile;
plot_unloading_phys(data_B_un, sys_B_un, y_plat_lb, col_meas_raw, col_B, ...
    '\DeltaC / C_0', '(c) Benchmark B: Unloading [1p0z]', 'northeast');

nexttile;
plot_single_model(data_C_val, sys_C, col_meas_raw, col_C, ...
    'Norm. Cap. Var.', '(d) Benchmark C: Cyclic [2p1z] (VAL)', 'best');

exportgraphics(fig2, 'fig2_unload.pdf', 'ContentType', 'vector');
fprintf('Exported vector figure: fig2_unload.pdf (%.1f x %.1f cm)\n', fig_w, fig_h);

%% ========================================================================
%  YARDIMCI FONKSIYONLAR
%  ========================================================================
function plot_single_model(data, sys, col_meas, col_mod, ylab, ttl, leg_loc)
    [y_sim, fit] = compare(data, sys);
    t = (0:numel(data.y)-1)' * data.Ts;
    plot(t, data.y, 'Color', col_meas, 'LineWidth', 1.2); hold on;
    plot(t, y_sim.y, 'Color', col_mod, 'LineWidth', 1.7);
    style_axes(gca, t, [data.y; y_sim.y], 'Time (s)', ylab, ttl);
    lgd = legend('Measured', sprintf('Model (%.1f%%)', fit), 'Location', leg_loc);
    style_legend(lgd, 8.0);
end

function plot_a2_overlay(d_raw, s_raw, d_flt, s_flt, col_mr, col_mf, col_sr, col_sf, ylab, ttl, leg_loc)
    [y_sim_r, fit_r] = compare(d_raw, s_raw);
    [y_sim_f, fit_f] = compare(d_flt, s_flt);
    t_r = (0:numel(d_raw.y)-1)' * d_raw.Ts;
    t_f = (0:numel(d_flt.y)-1)' * d_flt.Ts;
    h1 = plot(t_r, d_raw.y, 'Color', col_mr, 'LineWidth', 0.85); hold on;
    h2 = plot(t_f, d_flt.y, 'Color', col_mf, 'LineWidth', 1.3);
    h4 = plot(t_f, y_sim_f.y, '-',  'Color', col_sf, 'LineWidth', 1.9);
    h3 = plot(t_r, y_sim_r.y, '--', 'Color', col_sr, 'LineWidth', 1.4);
    y_all = [d_raw.y; d_flt.y; y_sim_r.y; y_sim_f.y];
    style_axes(gca, t_r, y_all, 'Time (s)', ylab, ttl);
    lgd = legend([h1, h2, h3, h4], ...
        'Meas. (Raw)', 'Meas. (Filt.)', ...
        sprintf('Model Raw (%.1f%%)', fit_r), sprintf('Model Filt. (%.1f%%)', fit_f), ...
        'Location', leg_loc);
    style_legend(lgd, 7.5);
end

function plot_unloading_phys(d_inv, sys, y_plat, col_meas, col_mod, ylab, ttl, leg_loc)
    [y_sim_inv, fit] = compare(d_inv, sys);
    t = (0:numel(d_inv.y)-1)' * d_inv.Ts;
    y_meas_phys = y_plat - d_inv.y;
    y_sim_phys  = y_plat - y_sim_inv.y;
    plot(t, y_meas_phys, 'Color', col_meas, 'LineWidth', 1.2); hold on;
    plot(t, y_sim_phys, 'Color', col_mod, 'LineWidth', 1.7);
    style_axes(gca, t, [y_meas_phys; y_sim_phys], 'Time (s)', ylab, ttl);
    lgd = legend('Measured', sprintf('Model (%.1f%%)', fit), 'Location', leg_loc);
    style_legend(lgd, 8.0);
end

function style_axes(ax, x_all, y_all, xlab, ylab, ttl)
    grid(ax, 'on');
    box(ax, 'on');
    xlim(ax, [x_all(1), x_all(end)]);
    y_min = min(y_all); y_max = max(y_all);
    yr = y_max - y_min;
    if yr <= 0, yr = 1; end
    ylim(ax, [y_min - 0.08*yr, y_max + 0.14*yr]);
    xlabel(ax, xlab, 'FontName', 'Times New Roman', 'FontSize', 9, 'FontWeight', 'bold');
    ylabel(ax, ylab, 'FontName', 'Times New Roman', 'FontSize', 9, 'FontWeight', 'bold');
    title(ax, ttl, 'FontName', 'Times New Roman', 'FontSize', 9.5, 'FontWeight', 'bold');
    set(ax, 'FontName', 'Times New Roman', 'FontSize', 8.5, 'LineWidth', 0.8, ...
        'GridAlpha', 0.25, 'TickDir', 'in');
end

function style_legend(lgd, fsize)
    set(lgd, 'FontName', 'Times New Roman', 'FontSize', fsize, ...
        'Color', [1 1 1], 'EdgeColor', [0.78 0.78 0.78], 'LineWidth', 0.6);
    lgd.ItemTokenSize = [14, 10];
end

function print_final_tf(label, sys, data_id, data_val)
    [~, fit_id, ~] = compare(data_id, sys);
    if ~isempty(data_val)
        [~, fit_val, ~] = compare(data_val, sys);
        val_str = sprintf('%6.2f%%', fit_val);
    else
        val_str = '   N/A ';
    end
    p = pole(sys);
    z = zero(sys);
    is_mp = isempty(z) || all(real(z) < 0);
    mp_str = 'YES'; if ~is_mp, mp_str = 'NO '; end
    tau_str = sprintf('%.4f ', -1 ./ real(p));
    fprintf('%-22s | ID: %6.2f%% | VAL: %s | MinPhase: %s | DC: %.4f\n', ...
        label, fit_id, val_str, mp_str, dcgain(sys));
    fprintf('   Num: [%s] | Den: [%s] | tau: [%s] s', ...
        num2str(sys.Numerator, '%.5g '), num2str(sys.Denominator, '%.5g '), strtrim(tau_str));
    if ~isempty(z)
        fprintf(' | Zeros: [%s]', num2str(z', '%.5g '));
    end
    fprintf('\n');
end

function [t_out, y_out] = read_wpd_csv(filename)
    txt = fileread(filename);
    if contains(txt, ';')
        txt = strrep(txt, ',', '.');
        lines = splitlines(strtrim(txt));
        data = zeros(numel(lines), 2);
        valid = false(numel(lines), 1);
        for i = 1:numel(lines)
            parts = strsplit(strtrim(lines{i}), ';');
            if numel(parts) >= 2
                v1 = str2double(parts{1}); v2 = str2double(parts{2});
                if ~isnan(v1) && ~isnan(v2)
                    data(i, :) = [v1, v2]; valid(i) = true;
                end
            end
        end
        data = data(valid, :);
    else
        data = readmatrix(filename);
    end
    [t_out, ~, ic] = unique(data(:,1), 'sorted');
    y_out = accumarray(ic, data(:,2), [], @mean);
end
