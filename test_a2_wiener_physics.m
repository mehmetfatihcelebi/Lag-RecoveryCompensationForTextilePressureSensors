%% ========================================================================
%  A2 WIENER PHYSICS DIAGNOSTIC:
%  1) Plots Force vs. DeltaC loops across all 6 cycles (reveals saturation)
%  2) Fits monotonic static calibration curve DeltaC = f(u) on loading data
%  3) Evaluates linear dynamics + inverse filtering on linearized u_stat(t)
%  ========================================================================
clear; clc; close all;

T_timc = readtable('timc_raw.csv');
Ts = 0.1; Fs = 1 / Ts;
N  = height(T_timc);
t  = (0:N-1)' * Ts;

u_raw = T_timc.Force_raw;
y_raw = T_timc.Sensor_raw;

% 0.5 Hz zero-phase Butterworth LPF (mevcut A2-Filt standardi)
[b_lp, a_lp] = butter(2, 0.5 / (Fs / 2), 'low');
u = filtfilt(b_lp, a_lp, u_raw);
y = filtfilt(b_lp, a_lp, y_raw);

y0 = mean(y(1:1500));  % t = 0..150 s tam durgun taban (~16.8 pF)
dC = max(0, y - y0);

fprintf('Resting baseline y0 (0..150 s): %.3f pF | Max dC: %.3f pF\n\n', y0, max(dC));

%% ------------------------------------------------------------------------
%  1. ALTI CEVRIMIN KUVVET vs. DELTA-C HALKALARINI CIZ (FIZIGI GORELIM)
%  ------------------------------------------------------------------------
% Dinamometre esigi u > 0.65 N olan aktif bolge + du/dt isaretine gore yuk/bosalt
du_dt = gradient(u, Ts);
is_load   = (u > 0.65) & (du_dt >  0.03);
is_unload = (u > 0.65) & (du_dt < -0.02);

% Statik kalibrasyon egrisi: Kuvvet -> dC (yukleme kolundan, power-law: dC = a * u^p)
% Not: Power-law (dC = a*u^p) her yerde birebir ve sonsuza patlamayan ters verir: u = (dC/a)^(1/p)
u_fit  = u(is_load);
dC_fit = dC(is_load);

% Log-log dogrusal regresyon: log(dC) = log(a) + p*log(u)
P_pow = polyfit(log(u_fit), log(dC_fit), 1);
p_exp = P_pow(1);
a_pow = exp(P_pow(2));

% Alternatif: Rasyonel doyum (Langmuir): dC = (a*u) / (1 + b*u) -> Lineerlestirme: u/dC = 1/a + (b/a)*u
P_rat = polyfit(u_fit, u_fit ./ dC_fit, 1);
a_rat = 1 / P_rat(2);
b_rat = P_rat(1) * a_rat;

dC_grid_u = linspace(0.05, 6.0, 300)';
dC_pow_pred = a_pow * (dC_grid_u .^ p_exp);
dC_rat_pred = (a_rat * dC_grid_u) ./ (1 + b_rat * dC_grid_u);

r2_pow = 1 - sum((dC_fit - a_pow*(u_fit.^p_exp)).^2) / sum((dC_fit - mean(dC_fit)).^2);
r2_rat = 1 - sum((dC_fit - (a_rat*u_fit)./(1 + b_rat*u_fit)).^2) / sum((dC_fit - mean(dC_fit)).^2);

fprintf('=== STATIC CALIBRATION FIT ON ALL LOADING BRANCHES (u > 0.65 N) ===\n');
fprintf('Power-law : dC = %.3f * u^(%.4f)          | R^2 = %.4f\n', a_pow, p_exp, r2_pow);
fprintf('Rational  : dC = (%.3f * u)/(1 + %.3f*u)  | R^2 = %.4f (Ceiling = %.2f pF)\n\n', ...
    a_rat, b_rat, r2_rat, a_rat/b_rat);

%% ------------------------------------------------------------------------
%  2. STATIK TERS KALIBRASYON SONRASI DINAMIK TANILAMA (Cevrim 4 ID -> Cevrim 5 VAL)
%  ------------------------------------------------------------------------
% Power-law tersi: tum dC araliginda sinirli ve duzgun
u_stat = (dC / a_pow) .^ (1 / p_exp);

% Cevrim 4 (ID: 5360..6263) ve Cevrim 5 (VAL: 6246..7164)
% + Sadece sonme (Deflation) pencereleri: ID (5701..6263), VAL (6605..7164)
idx_c4 = 5360 : 6263;
idx_c5 = 6246 : 7164;

idx_def_id  = 5701 : 6263;
idx_def_val = 6605 : 7164;

opt_e = tfestOptions('Display', 'off', 'EnforceStability', true, 'InitialCondition', 'estimate');

% (A) Tam Cevrim (u -> u_stat) 1p0z & 2p1z
d_c4 = iddata(u_stat(idx_c4), u(idx_c4), Ts);
d_c5 = iddata(u_stat(idx_c5), u(idx_c5), Ts);
sys_c_1p0z = tfest(d_c4, 1, 0, opt_e);

% (B) Sadece Sonme (Deflation: u -> u_stat) 1p0z
d_def_id  = iddata(u_stat(idx_def_id),  u(idx_def_id),  Ts);
d_def_val = iddata(u_stat(idx_def_val), u(idx_def_val), Ts);
sys_def_1p0z = tfest(d_def_id, 1, 0, opt_e);

fprintf('=== LINEARIZED DOMAIN (u -> u_stat) SYSTEM IDENTIFICATION ===\n');
print_lin_model('Full Cycle [1p0z]', sys_c_1p0z,   d_c4,     d_c5);
print_lin_model('Deflation  [1p0z]', sys_def_1p0z, d_def_id, d_def_val);
fprintf('\n');

%% ------------------------------------------------------------------------
%  3. TERS FILTRE TESTI (Statik Kalibre u_stat -> Ters Filtre u_hat)
%  ------------------------------------------------------------------------
% (1) Sadece sonme fazinda 1p0z ters filtre (tau_f = 3.0 s)
tau_f_def = 3.0;
[num_d, den_d] = tfdata(sys_def_1p0z, 'v');
num_d = num_d(find(abs(num_d) > 1e-12, 1, 'first'):end);
H_def_d = c2d(tf(den_d, conv(num_d, [tau_f_def, 1])), Ts, 'tustin');
[bd_def, ad_def] = tfdata(H_def_d, 'v');
bd_def = bd_def / ad_def(1); ad_def = ad_def / ad_def(1);

% VAL Deflation uzerinde ters filtre
y_dv = u_stat(idx_def_val);
u_dv = u(idx_def_val);
u_hat_dv = filter(bd_def, ad_def, y_dv - y_dv(1)) + dcgain(H_def_d) * y_dv(1);

rmse_dv_stat = sqrt(mean((u_dv - y_dv).^2));
rmse_dv_comp = sqrt(mean((u_dv - u_hat_dv).^2));
fit_dv_stat  = (1 - norm(u_dv - y_dv)     / norm(u_dv - mean(u_dv))) * 100;
fit_dv_comp  = (1 - norm(u_dv - u_hat_dv) / norm(u_dv - mean(u_dv))) * 100;

% (2) Tam Cevrim 4..6 (t = 536..789 s) ASIMETRIK ANAHTARLAMA:
%     Sisme (du_stat/dt >= 0): dogrudan u_stat (cunku sismede lag yok!)
%     Sonme (du_stat/dt <  0): H_def_d ters filtresi (yavas sonme lag'ini iptal eder!)
idx_all = 5360 : N;
t_all   = t(idx_all) - t(idx_all(1));
u_true_all = u(idx_all);
u_stat_all = u_stat(idx_all);

% Paralel calisan ters filtre + yumusak mod karisimi (chattering onleme)
u_inv_branch = filter(bd_def, ad_def, u_stat_all - u_stat_all(1)) + dcgain(H_def_d) * u_stat_all(1);
du_rate = gradient(u_stat_all, Ts);
% Basit faz anahtari (yumusak gecisli: alpha=0 sisme -> u_stat, alpha=1 sonme -> u_inv)
raw_mode = double(du_rate < -0.005);
[b_sm, a_sm] = butter(1, 0.15 / (Fs / 2), 'low'); % nedensel yumusatma (filter, filtfilt degil!)
alpha = min(1, max(0, filter(b_sm, a_sm, raw_mode)));
u_asym_all = (1 - alpha) .* u_stat_all + alpha .* u_inv_branch;

rmse_all_stat = sqrt(mean((u_true_all - u_stat_all).^2));
rmse_all_comp = sqrt(mean((u_true_all - u_asym_all).^2));
fit_all_stat  = (1 - norm(u_true_all - u_stat_all) / norm(u_true_all - mean(u_true_all))) * 100;
fit_all_comp  = (1 - norm(u_true_all - u_asym_all) / norm(u_true_all - mean(u_true_all))) * 100;

fprintf('=== INVERSE FILTERING IN LINEARIZED FORCE DOMAIN ===\n');
fprintf('VAL Deflation only : Static RMSE = %.3f N (Fit %5.1f%%) -> InvFilter RMSE = %.3f N (Fit %5.1f%%)\n', ...
    rmse_dv_stat, fit_dv_stat, rmse_dv_comp, fit_dv_comp);
fprintf('Cycles 4-6 (Asym.) : Static RMSE = %.3f N (Fit %5.1f%%) -> Asym.Comp RMSE = %.3f N (Fit %5.1f%%)\n', ...
    rmse_all_stat, fit_all_stat, rmse_all_comp, fit_all_comp);

%% ------------------------------------------------------------------------
%  4. GRAFIKLER
%  ------------------------------------------------------------------------
figure('Name', 'A2 Wiener Physics & Asymmetric Inverse Filtering', 'Color', 'w', 'Position', [50 70 1220 720]);
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% (a) Force vs DeltaC Hysteresis & Saturation Curve
nexttile;
plot(u(is_load),   dC(is_load),   '.', 'Color', [0.07 0.38 0.74], 'MarkerSize', 4); hold on;
plot(u(is_unload), dC(is_unload), '.', 'Color', [0.85 0.33 0.10], 'MarkerSize', 4);
plot(dC_grid_u, dC_pow_pred, 'k-',  'LineWidth', 2.0);
plot(dC_grid_u, dC_rat_pred, 'g--', 'LineWidth', 1.8);
grid on; box on; xlim([0, 6]); ylim([0, 11]);
xlabel('True Force u(t) (N)', 'FontWeight', 'bold');
ylabel('\DeltaC = y - y_0 (pF)', 'FontWeight', 'bold');
title('(a) Static Saturation & Hysteresis Across All 6 Cycles', 'FontWeight', 'bold');
legend('Loading (All 6 cyc.)', 'Unloading (All 6 cyc.)', ...
    sprintf('Power-law (R^2=%.3f)', r2_pow), sprintf('Rational (R^2=%.3f)', r2_rat), 'Location', 'southeast');

% (b) Full recording: True Force vs Statically Calibrated Force u_stat
nexttile;
plot(t, u, 'k-', 'LineWidth', 1.4); hold on;
plot(t, u_stat, '-', 'Color', [0.07 0.38 0.74], 'LineWidth', 1.2);
grid on; box on; xlim([250, t(end)]); ylim([-0.2, 6.5]);
xlabel('Time (s)', 'FontWeight', 'bold'); ylabel('Force (N)', 'FontWeight', 'bold');
title('(b) Static Calibration Alone (Saturation Fixed, Unloading Lag Remains)', 'FontWeight', 'bold');
legend('True Force u(t)', 'Static Calib. u_{stat} = f^{-1}(\DeltaC)', 'Location', 'northwest');

% (c) VAL Deflation Only: Static vs Inverse Filtered
nexttile;
t_dv = (0:numel(u_dv)-1)' * Ts;
plot(t_dv, u_dv, 'k-', 'LineWidth', 1.6); hold on;
plot(t_dv, y_dv, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.3);
plot(t_dv, u_hat_dv, '-', 'Color', [0.76 0.14 0.22], 'LineWidth', 1.7);
grid on; box on; xlim([0, t_dv(end)]);
xlabel('Time (s)', 'FontWeight', 'bold'); ylabel('Force (N)', 'FontWeight', 'bold');
title(sprintf('(c) VAL Deflation: Static RMSE %.2f N \\rightarrow Inv. %.2f N', rmse_dv_stat, rmse_dv_comp), 'FontWeight', 'bold');
legend('True Force', 'Static Calib. Only', 'Wiener + Inv. Filter', 'Location', 'best');

% (d) Continuous Multi-Cycle Asymmetric Switching (Cycles 4-6)
nexttile;
plot(t_all, u_true_all, 'k-', 'LineWidth', 1.6); hold on;
plot(t_all, u_stat_all, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2);
plot(t_all, u_asym_all, '-', 'Color', [0.04 0.52 0.34], 'LineWidth', 1.6);
grid on; box on; xlim([0, t_all(end)]);
xlabel('Time since Cycle 4 start (s)', 'FontWeight', 'bold'); ylabel('Force (N)', 'FontWeight', 'bold');
title(sprintf('(d) Cycles 4--6 Asymmetric Comp.: RMSE %.2f N \\rightarrow %.2f N', rmse_all_stat, rmse_all_comp), 'FontWeight', 'bold');
legend('True Force', 'Static Calib. Only', 'Asymmetric Inv. Comp.', 'Location', 'northwest');

function print_lin_model(lbl, sys, d_id, d_val)
    [~, fit_id]  = compare(d_id,  sys);
    [~, fit_val] = compare(d_val, sys);
    p = pole(sys);
    fprintf('%-18s | ID: %5.1f%% | VAL: %5.1f%% | Kdc = %.3f | tau = %.2f s\n', ...
        lbl, fit_id, fit_val, dcgain(sys), -1/real(p(1)));
end
