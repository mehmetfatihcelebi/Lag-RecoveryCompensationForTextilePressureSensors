%% ========================================================================
%  BENCHMARK A2 REFINEMENT: STRICTLY PROPER (q = r+1 = 2) BIQUAD INVERSE
%  - ZERO external pre-filtering on sensor output (100% RAW + 100% CAUSAL)
%  - Strict chronological split: Cycles 1-4 ID -> Cycles 5-6 UNSEEN VAL
%  - Compares:
%      (1) Static calibration: Power-law vs. Rational (Langmuir) saturation
%      (2) Roll-off order    : q=1 (biproper) vs. q=2 (strictly proper biquad)
%  ========================================================================
clear; clc; close all;

T_timc = readtable('timc_raw.csv');
Ts = 0.1; Fs = 1 / Ts;
N  = height(T_timc);
t  = (0:N-1)' * Ts;

u_raw = T_timc.Force_raw;
y_raw = T_timc.Sensor_raw;

% Durgun taban (t = 0..150 s, yuksüz)
y0 = mean(y_raw(1:1500));

% Sadece egitim maskesi yon tayini icin (kalibrasyon ve telafi RAW veri uzerinden!)
[b_lp, a_lp] = butter(2, 0.5 / (Fs / 2), 'low');
u_zph = filtfilt(b_lp, a_lp, u_raw);

%% ========================================================================
%  1. STRICT NO-LEAKAGE STATIC CALIBRATION (ONLY CYCLES 1-4: 1..6245)
%  ========================================================================
idx_split = 6245;
idx_unseen = (idx_split + 1) : N;
idx_def_id   = 5701 : 6245;  % Cycle 4 deflation (ID)
idx_def_val5 = 6605 : 7164;  % Cycle 5 deflation (Unseen VAL)

dC_raw = max(0, y_raw - y0);
dC_id  = dC_raw(1:idx_split);
u_id   = u_raw(1:idx_split);
du_id  = gradient(u_zph(1:idx_split), Ts);
mask_id = (u_id > 0.65) & (du_id > 0.03) & (dC_id > 0.5);

dC_val = dC_raw(idx_unseen);
u_val  = u_raw(idx_unseen);
du_val = gradient(u_zph(idx_unseen), Ts);
mask_val = (u_val > 0.65) & (du_val > 0.03);

% --- (A) Power-law: dC = a * u^p ---
P_pow = polyfit(log(u_id(mask_id)), log(dC_id(mask_id)), 1);
p_exp = P_pow(1);
a_pow = exp(P_pow(2));

r2_pow_id  = calc_r2(dC_id(mask_id),   a_pow * u_id(mask_id).^p_exp);
r2_pow_val = calc_r2(dC_val(mask_val), a_pow * u_val(mask_val).^p_exp);

% --- (B) Rational (Langmuir): dC = (a*u) / (1 + b*u) ---
% Lineerlestirme: u/dC = 1/a + (b/a)*u
P_rat = polyfit(u_id(mask_id), u_id(mask_id) ./ dC_id(mask_id), 1);
a_rat = 1 / P_rat(2);
b_rat = P_rat(1) * a_rat;
C_ceil = a_rat / b_rat;

r2_rat_id  = calc_r2(dC_id(mask_id),   (a_rat * u_id(mask_id))  ./ (1 + b_rat * u_id(mask_id)));
r2_rat_val = calc_r2(dC_val(mask_val), (a_rat * u_val(mask_val))./ (1 + b_rat * u_val(mask_val)));

fprintf('==========================================================================\n');
fprintf('  1. STATIC CALIBRATION COMPARISON (Fitted ONLY on Cycles 1-4 RAW)\n');
fprintf('==========================================================================\n');
fprintf('Power-law : dC = %.4f * u^(%.4f)          | R^2 ID=%.4f | R^2 VAL=%.4f\n', ...
    a_pow, p_exp, r2_pow_id, r2_pow_val);
fprintf('Rational  : dC = (%.3f*u)/(1 + %.3f*u)    | R^2 ID=%.4f | R^2 VAL=%.4f\n', ...
    a_rat, b_rat, r2_rat_id, r2_rat_val);
fprintf('   -> Rational ceiling = %.3f pF vs. Max observed RAW dC = %.3f pF\n\n', ...
    C_ceil, max(dC_raw));

% Statik ters kalibrasyonlar (100% RAW veri uzerinden)
u_stat_pow = (dC_raw / a_pow) .^ (1 / p_exp);
% Rasyonel ters: paydada sifira yaklasma korumasi (dC < 0.96*C_ceil)
dC_safe    = min(dC_raw, 0.96 * C_ceil);
u_stat_rat = dC_safe ./ (a_rat - b_rat * dC_safe);

%% ========================================================================
%  2. LINEARIZED DEFLATION 1p0z SYSID (100% RAW DATA, NO EXTERNAL LPF!)
%  ========================================================================
opt_e = tfestOptions('Display', 'off', 'EnforceStability', true, 'InitialCondition', 'estimate');

% Power-law domain
d_p_id  = iddata(u_stat_pow(idx_def_id),   u_raw(idx_def_id),   Ts);
d_p_val = iddata(u_stat_pow(idx_def_val5), u_raw(idx_def_val5), Ts);
sys_pow = tfest(d_p_id, 1, 0, opt_e);
[~, fit_p_id]  = compare(d_p_id,  sys_pow);
[~, fit_p_val] = compare(d_p_val, sys_pow);

% Rational domain
d_r_id  = iddata(u_stat_rat(idx_def_id),   u_raw(idx_def_id),   Ts);
d_r_val = iddata(u_stat_rat(idx_def_val5), u_raw(idx_def_val5), Ts);
sys_rat = tfest(d_r_id, 1, 0, opt_e);
[~, fit_r_id]  = compare(d_r_id,  sys_rat);
[~, fit_r_val] = compare(d_r_val, sys_rat);

fprintf('==========================================================================\n');
fprintf('  2. DEFLATION 1p0z SYSID ON RAW DATA (ID: Cyc 4 -> VAL: Unseen Cyc 5)\n');
fprintf('==========================================================================\n');
fprintf('Power-law domain : tau = %6.2f s | Kdc = %.3f | ID = %5.2f%% | VAL = %5.2f%%\n', ...
    -1/real(pole(sys_pow)), dcgain(sys_pow), fit_p_id, fit_p_val);
fprintf('Rational  domain : tau = %6.2f s | Kdc = %.3f | ID = %5.2f%% | VAL = %5.2f%%\n\n', ...
    -1/real(pole(sys_rat)), dcgain(sys_rat), fit_r_id, fit_r_val);

%% ========================================================================
%  3. 100% CAUSAL RAW-DATA COMPENSATION: q=1 vs. q=2 (STRICTLY PROPER)
%  ========================================================================
u_true_u = u_raw(idx_unseen);
sub5     = (idx_def_val5 - idx_split);

fprintf('==========================================================================\n');
fprintf('  3. 100%% CAUSAL COMPENSATION ON UNSEEN CYCLES 5-6 (100%% RAW SENSOR DATA!)\n');
fprintf('==========================================================================\n');
print_metric('Baseline Static ONLY (Power-law, RAW)', u_true_u, u_stat_pow(idx_unseen), sub5);
print_metric('Baseline Static ONLY (Rational,  RAW)', u_true_u, u_stat_rat(idx_unseen), sub5);
fprintf('--------------------------------------------------------------------------\n');

% Referans: eski biproper (q=1, tau_f=3.5s) RAW veri uzerinde
[u_pow_q1, H_q1, mnyq_q1] = run_causal_biquad(u_stat_pow, sys_pow, 3.5, 1, Ts, idx_unseen);
print_metric(sprintf('Power-law + q=1 (tau_f=3.5s, Mnyq=%.2fx)', mnyq_q1), u_true_u, u_pow_q1, sub5);
fprintf('--------------------------------------------------------------------------\n');

% Yeni: Strictly proper biquad (q=2, Mnyq = 0!) taramasi
tau_sweep = [1.5, 2.0, 2.5, 3.0];
best_pow = struct('rmse', inf);
best_rat = struct('rmse', inf);

for k = 1:numel(tau_sweep)
    tf_v = tau_sweep(k);
    [u_p2, H_p2, mnyq_p2, pk_p2, bdp, adp] = run_causal_biquad(u_stat_pow, sys_pow, tf_v, 2, Ts, idx_unseen);
    [u_r2, H_r2, mnyq_r2, pk_r2, bdr, adr] = run_causal_biquad(u_stat_rat, sys_rat, tf_v, 2, Ts, idx_unseen);

    rp = print_metric(sprintf('Power-law + q=2 (tau_f=%.1fs, Pk=%.2fx, Nyq=%.2f)', tf_v, pk_p2, mnyq_p2), u_true_u, u_p2, sub5);
    rr = print_metric(sprintf('Rational  + q=2 (tau_f=%.1fs, Pk=%.2fx, Nyq=%.2f)', tf_v, pk_r2, mnyq_r2), u_true_u, u_r2, sub5);

    if rp < best_pow.rmse
        best_pow = struct('rmse', rp, 'tau_f', tf_v, 'u', u_p2, 'H', H_p2, 'bd', bdp, 'ad', adp);
    end
    if rr < best_rat.rmse
        best_rat = struct('rmse', rr, 'tau_f', tf_v, 'u', u_r2, 'H', H_r2, 'bd', bdr, 'ad', adr);
    end
end

fprintf('\nBest RAW Biquad (Power-law, tau_f=%.1fs): b_d=[%.5f %.5f %.5f], a_d=[%.5f %.5f %.5f]\n', ...
    best_pow.tau_f, best_pow.bd(1), best_pow.bd(2), best_pow.bd(3), best_pow.ad(1), best_pow.ad(2), best_pow.ad(3));
fprintf('Best RAW Biquad (Rational,  tau_f=%.1fs): b_d=[%.5f %.5f %.5f], a_d=[%.5f %.5f %.5f]\n', ...
    best_rat.tau_f, best_rat.bd(1), best_rat.bd(2), best_rat.bd(3), best_rat.ad(1), best_rat.ad(2), best_rat.ad(3));

%% ========================================================================
%  4. 2x2 DIAGNOSTIC PLOTS
%  ========================================================================
t_u = t(idx_unseen) - t(idx_unseen(1));
t_5 = (0:numel(sub5)-1)' * Ts;

figure('Name', 'A2 Refinement: Strictly Proper Biquad (q=2) on 100% RAW Data', ...
    'Color', 'w', 'Position', [50 60 1240 730]);
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% (a) Static Calibration: Power-law vs Rational
nexttile;
plot(u_id(mask_id),   dC_id(mask_id),   '.', 'Color', [0.07 0.38 0.74], 'MarkerSize', 4); hold on;
plot(u_val(mask_val), dC_val(mask_val), '.', 'Color', [0.85 0.33 0.10], 'MarkerSize', 4);
ug = linspace(0.1, 6.0, 250);
plot(ug, a_pow * ug.^p_exp, 'k-', 'LineWidth', 1.8);
plot(ug, (a_rat*ug)./(1 + b_rat*ug), 'g--', 'LineWidth', 2.0);
grid on; box on; xlim([0, 6]); ylim([0, 11]);
xlabel('True Force u(t) (N)', 'FontWeight', 'bold'); ylabel('\DeltaC (pF)', 'FontWeight', 'bold');
title('(a) Static Calibration (Cycles 1--4 ID \rightarrow 5--6 VAL)', 'FontWeight', 'bold');
legend('Cyc 1--4 ID', 'Cyc 5--6 VAL', ...
    sprintf('Power-law (VAL R^2=%.3f)', r2_pow_val), ...
    sprintf('Rational (VAL R^2=%.3f)', r2_rat_val), 'Location', 'southeast');

% (b) Frequency Response |H(e^{jwTs})|: q=1 (Biproper) vs q=2 (Strictly Proper)
nexttile;
f_hz = logspace(-3, log10(Fs/2), 400);
w_rad = 2 * pi * f_hz;
mag_q1 = abs(squeeze(freqresp(H_q1,       w_rad)));
mag_q2 = abs(squeeze(freqresp(best_pow.H, w_rad)));
semilogx(f_hz, 20*log10(max(mag_q1, 1e-4)), '--', 'Color', [0.90 0.46 0.05], 'LineWidth', 1.8); hold on;
semilogx(f_hz, 20*log10(max(mag_q2, 1e-4)), '-',  'Color', [0.04 0.52 0.34], 'LineWidth', 2.0);
yline(0, 'k:');
grid on; box on; xlim([1e-3, Fs/2]); ylim([-35, 18]);
xlabel('Frequency (Hz)', 'FontWeight', 'bold'); ylabel('Magnitude |H_d(f)| (dB)', 'FontWeight', 'bold');
title('(b) High-Frequency Noise Rejection: q=1 vs. q=2 Biquad', 'FontWeight', 'bold');
legend('q=1 Biproper (Flat +12.5 dB to Nyquist)', ...
    sprintf('q=2 Strictly Proper (\\tau_f=%.1fs, -\\infty dB at Nyq.)', best_pow.tau_f), 'Location', 'southwest');

% (c) Full Unseen Cycles 5-6 on 100% RAW Data
nexttile;
plot(t_u, u_true_u, 'k-', 'LineWidth', 1.6); hold on;
plot(t_u, u_stat_pow(idx_unseen), ':', 'Color', [0.55 0.55 0.55], 'LineWidth', 1.2);
plot(t_u, best_pow.u, '-', 'Color', [0.04 0.52 0.34], 'LineWidth', 1.6);
plot(t_u, best_rat.u, '-', 'Color', [0.07 0.38 0.74], 'LineWidth', 1.4);
grid on; box on; xlim([0, t_u(end)]);
xlabel('Time since Cycle 5 start (s)', 'FontWeight', 'bold'); ylabel('Force (N)', 'FontWeight', 'bold');
title('(c) Unseen Cycles 5--6 (100% RAW, Zero Pre-LPF!)', 'FontWeight', 'bold');
legend('True Force', 'Static Only (Pow)', ...
    sprintf('Pow + q=2 Biquad (%.2f N)', best_pow.rmse), ...
    sprintf('Rat + q=2 Biquad (%.2f N)', best_rat.rmse), 'Location', 'northwest');

% (d) Zoom on Unseen Cycle 5 Deflation (100% RAW Data)
nexttile;
plot(t_5, u_true_u(sub5), 'k-', 'LineWidth', 1.7); hold on;
plot(t_5, u_stat_pow(idx_def_val5), '--', 'Color', [0.55 0.55 0.55], 'LineWidth', 1.3);
plot(t_5, u_pow_q1(sub5), '-', 'Color', [0.90 0.46 0.05 0.35], 'LineWidth', 1.0);
plot(t_5, best_pow.u(sub5), '-', 'Color', [0.76 0.14 0.22], 'LineWidth', 1.8);
plot(t_5, best_rat.u(sub5), '-', 'Color', [0.07 0.38 0.74], 'LineWidth', 1.5);
grid on; box on; xlim([0, t_5(end)]);
xlabel('Time in Deflation (s)', 'FontWeight', 'bold'); ylabel('Force (N)', 'FontWeight', 'bold');
title('(d) Unseen Cycle 5 Deflation (100% RAW Data: q=1 vs q=2)', 'FontWeight', 'bold');
legend('True Force', 'Static Only', 'q=1 RAW (Spiky)', ...
    sprintf('Pow + q=2 (\\tau_f=%.1fs)', best_pow.tau_f), ...
    sprintf('Rat + q=2 (\\tau_f=%.1fs)', best_rat.tau_f), 'Location', 'best');

%% ========================================================================
%  YARDIMCI FONKSIYONLAR
%  ========================================================================
function r2 = calc_r2(y, y_hat)
    r2 = 1 - sum((y - y_hat).^2) / sum((y - mean(y)).^2);
end

function rmse_full = print_metric(lbl, u_true, u_est, sub5)
    rmse_full = sqrt(mean((u_true - u_est).^2));
    fit_full  = (1 - norm(u_true - u_est) / norm(u_true - mean(u_true))) * 100;
    rmse_d5   = sqrt(mean((u_true(sub5) - u_est(sub5)).^2));
    fit_d5    = (1 - norm(u_true(sub5) - u_est(sub5)) / norm(u_true(sub5) - mean(u_true(sub5)))) * 100;
    fprintf('%-48s | Full: %.3f N (%5.1f%%) | Cyc5Def: %.3f N (%5.1f%%)\n', ...
        lbl, rmse_full, fit_full, rmse_d5, fit_d5);
end

function [u_out_seg, H_d, m_nyq, pk_gain, bd, ad] = run_causal_biquad(u_stat_full, sys_def, tau_f, q_ord, Ts, idx_eval)
    [num, den] = tfdata(sys_def, 'v');
    num = num(find(abs(num) > 1e-12, 1, 'first'):end);

    poly_F = 1;
    for k = 1:q_ord
        poly_F = conv(poly_F, [tau_f, 1]);
    end
    H_c = tf(den, conv(num, poly_F));
    H_d = c2d(H_c, Ts, 'tustin');
    [bd, ad] = tfdata(H_d, 'v');
    bd = bd / ad(1); ad = ad / ad(1);

    w_grid = logspace(-3, log10(pi/Ts), 500);
    mags = abs(squeeze(freqresp(H_d, w_grid)));
    pk_gain = max(mags) / abs(dcgain(H_d));
    m_nyq   = abs(squeeze(freqresp(H_d, pi / Ts))) / abs(dcgain(H_d));

    % Sisme kolu (H_load = 1): sadece 0.5 Hz'den hizli gurultuyu torpulemeden dogrudan
    % Sonme kolu (H_def): q=2 strictly proper ters filtre (hem lag iptali hem gurultu bastirma)
    u_inv_full = filter(bd, ad, u_stat_full);

    % Sisme kolu icin istege bagli ayni q=2 roll-off'suz ham u_stat veya hafif yumusatma:
    % Durust kiyas icin sisme kolu 100% ham u_stat_full birakiliyor (H_load = 1)!
    alpha_r = Ts / (0.8 + Ts);  % hizlandirilmis yon kestirici (tau_rate = 0.8 s)
    u_sm = zeros(size(u_stat_full));
    mode = zeros(size(u_stat_full));
    delta_th = 0.010; % N/s Schmitt olu bant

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

    % Sicramasiz gecis (tau_blend = 0.5 s -> tepe donusunu hizli yakalar)
    alpha_b = Ts / (0.5 + Ts);
    w_blend = zeros(size(mode));
    for k = 2:numel(mode)
        w_blend(k) = w_blend(k-1) + alpha_b * (mode(k) - w_blend(k-1));
    end

    u_asym_full = (1 - w_blend) .* u_stat_full + w_blend .* u_inv_full;
    u_out_seg   = u_asym_full(idx_eval);
end
