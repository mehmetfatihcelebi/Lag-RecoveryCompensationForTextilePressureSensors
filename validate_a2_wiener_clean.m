%% ========================================================================
%  BENCHMARK A2: STRICT NO-LEAKAGE WIENER + ASYMMETRIC INVERSE VALIDATION
%  - Static calibration (dC = a * u^p) fitted ONLY on Cycles 1-4 (t <= 624.5s)
%  - Dynamic deflation model (1p0z) identified ONLY on Cycle 4 deflation
%  - Evaluated STRICTLY OUT-OF-SAMPLE on unseen Cycles 5-6 (t > 624.5s)
%  - Tests 100% CAUSAL real-time compensation on both RAW and CAUSAL-LPF data
%  ========================================================================
clear; clc; close all;

T_timc = readtable('timc_raw.csv');
Ts = 0.1; Fs = 1 / Ts;
N  = height(T_timc);
t  = (0:N-1)' * Ts;

u_raw = T_timc.Force_raw;
y_raw = T_timc.Sensor_raw;

% 1) Tam durgun taban (t = 0..150 s, hicbir yuk yok -> sifir sizinti)
y0 = mean(y_raw(1:1500));

% 2) Offline SysID icin zero-phase LPF (sadece ID penceresinde kullanilacak)
%    Real-time telafi icin %100 NEDENSEL (causal) LPF (filter, filtfilt degil!)
[b_lp, a_lp] = butter(2, 0.5 / (Fs / 2), 'low');
u_zph = filtfilt(b_lp, a_lp, u_raw);
y_zph = filtfilt(b_lp, a_lp, y_raw);

y_causal = filter(b_lp, a_lp, y_raw - y0) + y0;

%% ========================================================================
%  A. STRICT CHRONOLOGICAL SPLIT (Cycles 1-4 ID | Cycles 5-6 UNSEEN VAL)
%  ========================================================================
idx_split = 6245;  % t = 624.5 s (Cevrim 4 ile Cevrim 5 arasi vadi)

% --- Statik Kalibrasyon: SADECE Cevrim 1-4 yukleme kollarindan (ham veri!) ---
dC_raw_id = max(1e-6, y_raw(1:idx_split) - y0);
u_id_all  = u_raw(1:idx_split);
du_dt_id  = gradient(u_zph(1:idx_split), Ts); % sadece yon maskesi icin

mask_load_id = (u_id_all > 0.65) & (du_dt_id > 0.03) & (dC_raw_id > 0.5);
P_pow = polyfit(log(u_id_all(mask_load_id)), log(dC_raw_id(mask_load_id)), 1);
p_exp = P_pow(1);
a_pow = exp(P_pow(2));

dC_pred_id = a_pow * (u_id_all(mask_load_id) .^ p_exp);
r2_cal_id  = 1 - sum((dC_raw_id(mask_load_id) - dC_pred_id).^2) / ...
                 sum((dC_raw_id(mask_load_id) - mean(dC_raw_id(mask_load_id))).^2);

% Ayni kalibrasyonun gorulmemis Cevrim 5-6 yukleme kollarindaki R^2 skoru
dC_raw_val = max(1e-6, y_raw(idx_split+1:end) - y0);
u_val_all  = u_raw(idx_split+1:end);
du_dt_val  = gradient(u_zph(idx_split+1:end), Ts);
mask_load_val = (u_val_all > 0.65) & (du_dt_val > 0.03);
dC_pred_val = a_pow * (u_val_all(mask_load_val) .^ p_exp);
r2_cal_val  = 1 - sum((dC_raw_val(mask_load_val) - dC_pred_val).^2) / ...
                  sum((dC_raw_val(mask_load_val) - mean(dC_raw_val(mask_load_val))).^2);

fprintf('=========================================================================\n');
fprintf('  1. STRICT NO-LEAKAGE STATIC CALIBRATION (Fitted ONLY on Cycles 1-4)\n');
fprintf('=========================================================================\n');
fprintf('Resting baseline y0 (0..150 s) : %.3f pF\n', y0);
fprintf('Power-law model                : dC = %.4f * u^(%.4f)\n', a_pow, p_exp);
fprintf('Calibration R^2 (Cycles 1-4 ID): %.4f\n', r2_cal_id);
fprintf('Calibration R^2 (Cycles 5-6 VAL): %.4f (unseen loading!)\n\n', r2_cal_val);

% Statik ters kalibrasyon: u_stat = (dC / a)^(1/p)
u_stat_raw    = (max(0, y_raw    - y0) / a_pow) .^ (1 / p_exp);
u_stat_zph    = (max(0, y_zph    - y0) / a_pow) .^ (1 / p_exp);
u_stat_causal = (max(0, y_causal - y0) / a_pow) .^ (1 / p_exp);

%% ========================================================================
%  B. LINEARIZED DOMAIN SYSTEM IDENTIFICATION (OFFLINE)
%     - Inflation check: prove loading has negligible lag
%     - Deflation ID   : Cycle 4 deflation (5701..6245, +3.0 s shift)
%     - Deflation VAL  : Cycle 5 deflation (6605..7164, unseen!)
%  ========================================================================
idx_inf_val5 = 6246 : 6575;  % Unseen Cycle 5 inflation
idx_inf_val6 = 7165 : 7470;  % Unseen Cycle 6 inflation
idx_def_id   = 5701 : 6245;  % Cycle 4 deflation (ID)
idx_def_val5 = 6605 : 7164;  % Cycle 5 deflation (Unseen VAL)

% Sisme (Inflation) dogrulama metrikleri (yalnizca statik kalibrasyon!)
rmse_inf5 = sqrt(mean((u_raw(idx_inf_val5) - u_stat_raw(idx_inf_val5)).^2));
fit_inf5  = (1 - norm(u_raw(idx_inf_val5) - u_stat_raw(idx_inf_val5)) / ...
                 norm(u_raw(idx_inf_val5) - mean(u_raw(idx_inf_val5)))) * 100;
rmse_inf6 = sqrt(mean((u_raw(idx_inf_val6) - u_stat_raw(idx_inf_val6)).^2));
fit_inf6  = (1 - norm(u_raw(idx_inf_val6) - u_stat_raw(idx_inf_val6)) / ...
                 norm(u_raw(idx_inf_val6) - mean(u_raw(idx_inf_val6)))) * 100;

% Sonme (Deflation) 1p0z tanilama: Raw ve Zph (offline ID)
opt_e = tfestOptions('Display', 'off', 'EnforceStability', true, 'InitialCondition', 'estimate');

d_def_raw_id  = iddata(u_stat_raw(idx_def_id),   u_raw(idx_def_id),   Ts);
d_def_raw_val = iddata(u_stat_raw(idx_def_val5), u_raw(idx_def_val5), Ts);
sys_def_raw   = tfest(d_def_raw_id, 1, 0, opt_e);

d_def_flt_id  = iddata(u_stat_zph(idx_def_id),   u_zph(idx_def_id),   Ts);
d_def_flt_val = iddata(u_stat_zph(idx_def_val5), u_zph(idx_def_val5), Ts);
sys_def_flt   = tfest(d_def_flt_id, 1, 0, opt_e);

[~, fit_dr_id]  = compare(d_def_raw_id,  sys_def_raw);
[~, fit_dr_val] = compare(d_def_raw_val, sys_def_raw);
[~, fit_df_id]  = compare(d_def_flt_id,  sys_def_flt);
[~, fit_df_val] = compare(d_def_flt_val, sys_def_flt);

[num_r, den_r] = tfdata(sys_def_raw, 'v'); num_r = num_r(end);
[num_f, den_f] = tfdata(sys_def_flt, 'v'); num_f = num_f(end);

fprintf('=========================================================================\n');
fprintf('  2. LINEARIZED DYNAMIC IDENTIFICATION (No-Leakage)\n');
fprintf('=========================================================================\n');
fprintf('Unseen Inflation (Static Only, H_load = 1):\n');
fprintf('  Cycle 5 Inf (RAW) : RMSE = %.3f N | Fit = %5.1f%%\n', rmse_inf5, fit_inf5);
fprintf('  Cycle 6 Inf (RAW) : RMSE = %.3f N | Fit = %5.1f%%\n\n', rmse_inf6, fit_inf6);

fprintf('Deflation 1p0z Model (ID: Cycle 4 -> VAL: Unseen Cycle 5):\n');
fprintf('  A2-Raw Def  : G(s) = %.5f / (s + %.5f) | tau = %.2f s | Kdc = %.3f | ID: %5.2f%% | VAL: %5.2f%%\n', ...
    num_r, den_r(2), 1/den_r(2), dcgain(sys_def_raw), fit_dr_id, fit_dr_val);
fprintf('  A2-Filt Def : G(s) = %.5f / (s + %.5f) | tau = %.2f s | Kdc = %.3f | ID: %5.2f%% | VAL: %5.2f%%\n\n', ...
    num_f, den_f(2), 1/den_f(2), dcgain(sys_def_flt), fit_df_id, fit_df_val);

%% ========================================================================
%  C. 100% CAUSAL REAL-TIME INVERSE FILTERING SWEEP ON UNSEEN CYCLES 5-6
%  ========================================================================
idx_unseen = (idx_split + 1) : N;  % t = 624.6 .. 789.4 s (164.9 s unseen!)
t_unseen   = t(idx_unseen) - t(idx_unseen(1));
u_true_u   = u_raw(idx_unseen);

tau_list = [2.5, 3.5, 5.0];

fprintf('=========================================================================\n');
fprintf('  3. 100%% CAUSAL ASYMMETRIC COMPENSATION ON UNSEEN CYCLES 5-6 (165 s)\n');
fprintf('=========================================================================\n');

rmse_u_stat_raw = sqrt(mean((u_true_u - u_stat_raw(idx_unseen)).^2));
fit_u_stat_raw  = (1 - norm(u_true_u - u_stat_raw(idx_unseen)) / norm(u_true_u - mean(u_true_u))) * 100;
fprintf('Baseline (Static Calib Only, RAW)        : RMSE = %.3f N | Fit = %5.1f%%\n', rmse_u_stat_raw, fit_u_stat_raw);

rmse_u_stat_cau = sqrt(mean((u_true_u - u_stat_causal(idx_unseen)).^2));
fit_u_stat_cau  = (1 - norm(u_true_u - u_stat_causal(idx_unseen)) / norm(u_true_u - mean(u_true_u))) * 100;
fprintf('Baseline (Static Calib Only, CAUSAL-LPF) : RMSE = %.3f N | Fit = %5.1f%%\n\n', rmse_u_stat_cau, fit_u_stat_cau);

best_raw = struct(); best_cau = struct();
for k = 1:numel(tau_list)
    tf_val = tau_list(k);
    [u_comp_r, rel_hf_r, bd_r, ad_r] = run_causal_asym(u_stat_raw,    sys_def_raw, tf_val, Ts, idx_unseen);
    [u_comp_c, rel_hf_c, bd_c, ad_c] = run_causal_asym(u_stat_causal, sys_def_flt, tf_val, Ts, idx_unseen);

    rmse_r = sqrt(mean((u_true_u - u_comp_r).^2));
    fit_r  = (1 - norm(u_true_u - u_comp_r) / norm(u_true_u - mean(u_true_u))) * 100;

    rmse_c = sqrt(mean((u_true_u - u_comp_c).^2));
    fit_c  = (1 - norm(u_true_u - u_comp_c) / norm(u_true_u - mean(u_true_u))) * 100;

    % Sadece Cycle 5 Deflation alt-penceresi (unseen)
    sub5 = (idx_def_val5 - idx_split);
    rmse_r5 = sqrt(mean((u_true_u(sub5) - u_comp_r(sub5)).^2));
    rmse_c5 = sqrt(mean((u_true_u(sub5) - u_comp_c(sub5)).^2));
    rmse_s5 = sqrt(mean((u_true_u(sub5) - u_stat_causal(idx_def_val5)).^2));

    fprintf('tau_f = %.1f s | RelHF = %.2fx:\n', tf_val, rel_hf_c);
    fprintf('   RAW (no pre-LPF)  -> Full Unseen RMSE: %.3f N (Fit %5.1f%%) | Cyc5 Def: %.3f -> %.3f N\n', ...
        rmse_r, fit_r, rmse_s5, rmse_r5);
    fprintf('   CAUSAL 0.5Hz LPF  -> Full Unseen RMSE: %.3f N (Fit %5.1f%%) | Cyc5 Def: %.3f -> %.3f N\n', ...
        rmse_c, fit_c, rmse_s5, rmse_c5);

    if tf_val == 3.5
        best_raw.u_comp = u_comp_r; best_raw.rmse = rmse_r; best_raw.fit = fit_r; best_raw.bd = bd_r; best_raw.ad = ad_r;
        best_cau.u_comp = u_comp_c; best_cau.rmse = rmse_c; best_cau.fit = fit_c; best_cau.bd = bd_c; best_cau.ad = ad_c;
        best_cau.rmse5  = rmse_c5;  best_cau.rmse_s5 = rmse_s5;
    end
end
fprintf('\nSelected tau_f = 3.5 s Tustin coeffs (A2-Filt Def):\n');
fprintf('  b_d = [%.5f, %.5f] | a_d = [%.5f, %.5f]\n', best_cau.bd(1), best_cau.bd(2), best_cau.ad(1), best_cau.ad(2));

%% ========================================================================
%  D. 2x2 DIAGNOSTIC PLOTS
%  ========================================================================
figure('Name', 'A2 Strict No-Leakage Validation (Cycles 1-4 ID -> Cycles 5-6 VAL)', ...
    'Color', 'w', 'Position', [50 70 1220 720]);
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% (a) Calibration generalization: Cycles 1-4 (ID) vs Cycles 5-6 (VAL)
nexttile;
plot(u_id_all(mask_load_id),   dC_raw_id(mask_load_id),   '.', 'Color', [0.07 0.38 0.74], 'MarkerSize', 5); hold on;
plot(u_val_all(mask_load_val), dC_raw_val(mask_load_val), '.', 'Color', [0.85 0.33 0.10], 'MarkerSize', 5);
ug = linspace(0.1, 6.0, 200);
plot(ug, a_pow * ug.^p_exp, 'k-', 'LineWidth', 2.0);
grid on; box on; xlim([0, 6]); ylim([0, 10.5]);
xlabel('True Force u(t) (N)', 'FontWeight', 'bold'); ylabel('\DeltaC (pF)', 'FontWeight', 'bold');
title('(a) Static Calibration (Fit on Cyc 1--4, Tested on Cyc 5--6)', 'FontWeight', 'bold');
legend(sprintf('Cyc 1--4 ID (R^2=%.3f)', r2_cal_id), ...
       sprintf('Cyc 5--6 VAL (R^2=%.3f)', r2_cal_val), ...
       sprintf('%.2f u^{%.3f}', a_pow, p_exp), 'Location', 'southeast');

% (b) Deflation forward model validation (Unseen Cycle 5)
nexttile;
t_d5 = (0:numel(idx_def_val5)-1)' * Ts;
y_sim_d5 = compare(d_def_flt_val, sys_def_flt);
plot(t_d5, u_stat_raw(idx_def_val5), '-', 'Color', [0.70 0.72 0.76], 'LineWidth', 1.0); hold on;
plot(t_d5, u_stat_zph(idx_def_val5), 'k-', 'LineWidth', 1.4);
plot(t_d5, y_sim_d5.y, '--', 'Color', [0.76 0.14 0.22], 'LineWidth', 1.8);
grid on; box on; xlim([0, t_d5(end)]);
xlabel('Time (s)', 'FontWeight', 'bold'); ylabel('Linearized Force u_{stat} (N)', 'FontWeight', 'bold');
title(sprintf('(b) Unseen Cycle 5 Deflation SysID (1p0z, VAL Fit %.1f%%)', fit_df_val), 'FontWeight', 'bold');
legend('Raw u_{stat}', 'Filtered u_{stat}', '1p0z Model', 'Location', 'best');

% (c) 100% Causal Compensation on Unseen Cycles 5-6 (RAW vs CAUSAL-LPF, tau_f = 3.5 s)
nexttile;
plot(t_unseen, u_true_u, 'k-', 'LineWidth', 1.6); hold on;
plot(t_unseen, u_stat_causal(idx_unseen), ':', 'Color', [0.45 0.47 0.52], 'LineWidth', 1.3);
plot(t_unseen, best_raw.u_comp, '-', 'Color', [0.90 0.46 0.05 0.45], 'LineWidth', 1.0);
plot(t_unseen, best_cau.u_comp, '-', 'Color', [0.04 0.52 0.34], 'LineWidth', 1.7);
grid on; box on; xlim([0, t_unseen(end)]);
xlabel('Time since Cycle 5 start (s)', 'FontWeight', 'bold'); ylabel('Force (N)', 'FontWeight', 'bold');
title(sprintf('(c) Unseen Cycles 5--6 (100%% Causal, \\tau_f=3.5s): RMSE %.2f\\rightarrow%.2f N', ...
    rmse_u_stat_cau, best_cau.rmse), 'FontWeight', 'bold');
legend('True Force', 'Static Only', ...
    sprintf('Causal Inv. RAW (%.2f N)', best_raw.rmse), ...
    sprintf('Causal Inv. LPF (%.2f N)', best_cau.rmse), 'Location', 'northwest');

% (d) Zoom on Unseen Cycle 5 Deflation (Static vs Causal Inverse)
nexttile;
sub5 = (idx_def_val5 - idx_split);
t5   = (0:numel(sub5)-1)' * Ts;
plot(t5, u_true_u(sub5), 'k-', 'LineWidth', 1.7); hold on;
plot(t5, u_stat_causal(idx_def_val5), '--', 'Color', [0.45 0.47 0.52], 'LineWidth', 1.4);
plot(t5, best_raw.u_comp(sub5), '-', 'Color', [0.90 0.46 0.05 0.45], 'LineWidth', 1.0);
plot(t5, best_cau.u_comp(sub5), '-', 'Color', [0.76 0.14 0.22], 'LineWidth', 1.8);
grid on; box on; xlim([0, t5(end)]);
xlabel('Time in Deflation (s)', 'FontWeight', 'bold'); ylabel('Force (N)', 'FontWeight', 'bold');
title(sprintf('(d) Unseen Cycle 5 Deflation: RMSE %.2f \\rightarrow %.2f N', ...
    best_cau.rmse_s5, best_cau.rmse5), 'FontWeight', 'bold');
legend('True Force', 'Static Calib Only', 'Causal Inv. (RAW)', 'Causal Inv. (LPF)', 'Location', 'best');

%% ========================================================================
%  YARDIMCI FONKSIYON: %100 NEDENSEL ASIMETRIK ANAHTARLAMALI TERS FILTRE
%  ========================================================================
function [u_out_seg, rel_hf, bd, ad] = run_causal_asym(u_stat_full, sys_def, tau_f, Ts, idx_eval)
    [num, den] = tfdata(sys_def, 'v');
    num = num(find(abs(num) > 1e-12, 1, 'first'):end);
    H_c = tf(den, conv(num, [tau_f, 1]));
    H_d = c2d(H_c, Ts, 'tustin');
    [bd, ad] = tfdata(H_d, 'v');
    bd = bd / ad(1); ad = ad / ad(1);
    rel_hf = abs(squeeze(freqresp(H_d, pi / Ts))) / abs(dcgain(H_d));

    % Tum zaman boyunca %100 nedensel filtreleme (baslangic 0'da durgun)
    u_inv_full = filter(bd, ad, u_stat_full);

    % %100 nedensel yon algilayici (1. derece LPF + geri fark + Schmitt olu bant)
    alpha_r = Ts / (1.5 + Ts); % tau_rate = 1.5 s
    u_sm = zeros(size(u_stat_full));
    mode = zeros(size(u_stat_full)); % 0 = inflation (H_load=1), 1 = deflation (H_def)
    delta_th = 0.008; % N/s olu bant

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

    % Sicramasiz (bumpless) gecis icin nedensel 1. derece karisim (tau_blend = 1.0 s)
    alpha_b = Ts / (1.0 + Ts);
    w_blend = zeros(size(mode));
    for k = 2:numel(mode)
        w_blend(k) = w_blend(k-1) + alpha_b * (mode(k) - w_blend(k-1));
    end

    u_asym_full = (1 - w_blend) .* u_stat_full + w_blend .* u_inv_full;
    u_out_seg   = u_asym_full(idx_eval);
end
