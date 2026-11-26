%% ========================================================================
%  A2 DIAGNOSTIC: BASELINE DRIFT, IODELAY = 0.1s, & EQ.(6) VERIFICATION
%  Tests both Full-Cycle (unified) and Directional (Inf/Def) models
%  with honest zero-offset incremental signals (du, dy) and LHP zero check.
%  ========================================================================
clear; clc; close all;

T_timc = readtable('timc_raw.csv');
Ts = 0.1; Fs = 1 / Ts;
s_a2 = 30; % +3.0 s faz sinir kaydirmasi (yonlu testler icin)

u_raw = T_timc.Force_raw;
y_raw = T_timc.Sensor_raw;

fc_lp = 0.5;
[b_lp, a_lp] = butter(2, fc_lp / (Fs / 2), 'low');
u_flt = filtfilt(b_lp, a_lp, u_raw);
y_flt = filtfilt(b_lp, a_lp, y_raw);

y_base0 = min(y_raw(1:50));
fprintf('=== 1. BASELINE DRIFT SANITY CHECK ===\n');
fprintf('t=0..5s  (1:50)  : u_min=%.3f N | y_min=%.3f pF\n', min(u_raw(1:50)), y_base0);
fprintf('ID Start (5360)  : u=%.3f N     | y-y_base0=%.3f pF\n', u_flt(5360), y_flt(5360) - y_base0);
fprintf('VAL Start(6246)  : u=%.3f N     | y-y_base0=%.3f pF\n', u_flt(6246), y_flt(6246) - y_base0);
fprintf('ID Inf   dU=%.2f N, dY=%.2f pF  -> Incremental gain dY/dU = %.3f pF/N\n', ...
    u_flt(5697)-u_flt(5390), y_flt(5697)-y_flt(5390), ...
    (y_flt(5697)-y_flt(5390))/(u_flt(5697)-u_flt(5390)));
fprintf('ID Def   dU=%.2f N, dY=%.2f pF  -> Incremental gain dY/dU = %.3f pF/N\n\n', ...
    u_flt(6263)-u_flt(5701), y_flt(6263)-y_flt(5701), ...
    (y_flt(6263)-y_flt(5701))/(u_flt(6263)-u_flt(5701)));

opt_z = tfestOptions('Display', 'off', 'EnforceStability', true, 'InitialCondition', 'zero');
opt_e = tfestOptions('Display', 'off', 'EnforceStability', true, 'InitialCondition', 'estimate');

%% ========================================================================
%  2. FULL-CYCLE UNIFIED TEST (ID: 5360..6263 | VAL: 6246..7164)
%     Yerel cevrim baslangici sifirlanmis: du = u - u(1), dy = y - y(1)
%  ========================================================================
idx_cyc_id  = 5360 : 6263;
idx_cyc_val = 6246 : 7164;

du_cid = u_flt(idx_cyc_id)  - u_flt(idx_cyc_id(1));
dy_cid = y_flt(idx_cyc_id)  - y_flt(idx_cyc_id(1));
du_cvl = u_flt(idx_cyc_val) - u_flt(idx_cyc_val(1));
dy_cvl = y_flt(idx_cyc_val) - y_flt(idx_cyc_val(1));

d_cyc_id  = iddata(dy_cid, du_cid, Ts);
d_cyc_val = iddata(dy_cvl, du_cvl, Ts);

% Yayinlanmis Denklem (6): exp(-0.1s) * (1.831s + 0.1022) / (s + 0.1253)
sys_eq6 = tf([1.831, 0.1022], [1, 0.1253], 'IODelay', 0.1);

sys_c_1p1z_d = tfest(d_cyc_id, 1, 1, 0.1, opt_z);
sys_c_1p0z_d = tfest(d_cyc_id, 1, 0, 0.1, opt_z);
sys_c_2p1z_d = tfest(d_cyc_id, 2, 1, 0.1, opt_z);

fprintf('=== 2. FULL-CYCLE (A2-Filt, Local Zeroed, IODelay = 0.1s) ===\n');
r_eq6  = eval_cand('Eq.(6) [1p1z+0.1s]', sys_eq6,      d_cyc_id, d_cyc_val, 0.0, u_flt(idx_cyc_val(1)));
r_c11  = eval_cand('Cyc 1p1z + 0.1s',    sys_c_1p1z_d, d_cyc_id, d_cyc_val, 0.0, u_flt(idx_cyc_val(1)));
r_c10  = eval_cand('Cyc 1p0z + 0.1s',    sys_c_1p0z_d, d_cyc_id, d_cyc_val, 1.5, u_flt(idx_cyc_val(1)));
r_c21  = eval_cand('Cyc 2p1z + 0.1s',    sys_c_2p1z_d, d_cyc_id, d_cyc_val, 1.5, u_flt(idx_cyc_val(1)));
fprintf('\n');

%% ========================================================================
%  3. DIRECTIONAL TEST WITH LOCAL ZEROING (Inflation & Deflation, +3.0s)
%  ========================================================================
idx_inf_id  = (5360+s_a2) : 5697;
idx_inf_val = (6246+s_a2) : 6545;
idx_def_id  = (5671+s_a2) : 6263;
idx_def_val = (6575+s_a2) : 7164;

d_inf_id  = iddata(y_flt(idx_inf_id)  - y_flt(idx_inf_id(1)),  u_flt(idx_inf_id)  - u_flt(idx_inf_id(1)),  Ts);
d_inf_val = iddata(y_flt(idx_inf_val) - y_flt(idx_inf_val(1)), u_flt(idx_inf_val) - u_flt(idx_inf_val(1)), Ts);

d_def_id  = iddata(y_flt(idx_def_id)  - y_flt(idx_def_id(1)),  u_flt(idx_def_id)  - u_flt(idx_def_id(1)),  Ts);
d_def_val = iddata(y_flt(idx_def_val) - y_flt(idx_def_val(1)), u_flt(idx_def_val) - u_flt(idx_def_val(1)), Ts);

sys_inf_1p0z = tfest(d_inf_id, 1, 0, 0.1, opt_z);
sys_inf_1p1z = tfest(d_inf_id, 1, 1, 0.1, opt_z);
sys_inf_2p1z = tfest(d_inf_id, 2, 1, 0.1, opt_z);

sys_def_1p0z = tfest(d_def_id, 1, 0, 0.1, opt_z);
sys_def_1p1z = tfest(d_def_id, 1, 1, 0.1, opt_z);

fprintf('=== 3A. INFLATION ONLY (A2-Filt, Local Zeroed, IODelay = 0.1s) ===\n');
r_i10 = eval_cand('Inf 1p0z + 0.1s', sys_inf_1p0z, d_inf_id, d_inf_val, 1.5, u_flt(idx_inf_val(1)));
r_i11 = eval_cand('Inf 1p1z + 0.1s', sys_inf_1p1z, d_inf_id, d_inf_val, 0.0, u_flt(idx_inf_val(1)));
r_i21 = eval_cand('Inf 2p1z + 0.1s', sys_inf_2p1z, d_inf_id, d_inf_val, 1.5, u_flt(idx_inf_val(1)));
fprintf('\n');

fprintf('=== 3B. DEFLATION ONLY (A2-Filt, Local Zeroed, IODelay = 0.1s) ===\n');
r_d10 = eval_cand('Def 1p0z + 0.1s', sys_def_1p0z, d_def_id, d_def_val, 1.5, u_flt(idx_def_val(1)));
r_d11 = eval_cand('Def 1p1z + 0.1s', sys_def_1p1z, d_def_id, d_def_val, 0.0, u_flt(idx_def_val(1)));
fprintf('\n');

%% ========================================================================
%  4. TESHIS GRAFIKLERI
%  ========================================================================
figure('Name', 'A2 Delay + Local-Zeroed Inverse Filtering Diagnostic', 'Color', 'w', 'Position', [60 80 1200 720]);
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% (a) Full cycle: Eq.(6) & Cyc 1p1z inverse
nexttile;
plot_res_pair(r_eq6, r_c11, 'Eq.(6) Inv.', 'Cyc 1p1z Inv.', '(a) Full Cycle (VAL): 1p1z + 0.1s');

% (b) Full cycle: Cyc 1p0z & Cyc 2p1z inverse
nexttile;
plot_res_pair(r_c10, r_c21, 'Cyc 1p0z Inv.', 'Cyc 2p1z Inv.', '(b) Full Cycle (VAL): 1p0z & 2p1z + 0.1s');

% (c) Inflation only
nexttile;
plot_res_pair(r_i10, r_i11, 'Inf 1p0z Inv.', 'Inf 1p1z Inv.', '(c) Inflation Only (VAL, Local Zeroed)');

% (d) Deflation only
nexttile;
plot_res_pair(r_d10, r_d11, 'Def 1p0z Inv.', 'Def 1p1z Inv.', '(d) Deflation Only (VAL, Local Zeroed)');

%% ========================================================================
%  YARDIMCI FONKSIYONLAR
%  ========================================================================
function res = eval_cand(lbl, sys, d_id, d_val, tau_f, u0_abs)
    [~, fit_id]  = compare(d_id,  sys);
    [~, fit_val] = compare(d_val, sys);

    p = pole(sys);
    z = zero(sys);
    K_dc = dcgain(sys);
    is_mp = isempty(z) || all(real(z) < 0);

    z_str = 'none';
    if ~isempty(z), z_str = strtrim(num2str(z', '%.4f ')); end
    tau_str = strtrim(num2str((-1 ./ real(p))', '%.2f '));

    t = (0:numel(d_val.y)-1)' * d_val.Ts;
    u_true = d_val.u + u0_abs;
    u_stat = d_val.y / K_dc + u0_abs;

    rmse_st = sqrt(mean((u_true - u_stat).^2));
    fit_st  = (1 - norm(u_true - u_stat) / norm(u_true - mean(u_true))) * 100;

    res.t = t; res.u_true = u_true; res.u_stat = u_stat;
    res.is_mp = is_mp; res.u_comp = nan(size(t));

    if ~is_mp
        fprintf('%-20s | ID:%5.1f%% | VAL:%5.1f%% | Kdc=%5.3f | tau=[%s]s | Z=[%s] -> RHP ZERO (SKIP)\n', ...
            lbl, fit_id, fit_val, K_dc, tau_str, z_str);
        res.rmse_cp = NaN; res.fit_cp = NaN;
        return;
    end

    % Rasyonel kismi ayir (e^-0.1s kismini tersleme disinda birak)
    sys_rat = sys;
    sys_rat.IODelay = 0;
    [num, den] = tfdata(sys_rat, 'v');
    num = num(find(abs(num) > 1e-12, 1, 'first'):end);
    den = den(find(abs(den) > 1e-12, 1, 'first'):end);
    r = (numel(den) - 1) - (numel(num) - 1);

    poly_F = 1;
    if r > 0 && tau_f > 0
        for k = 1:r, poly_F = conv(poly_F, [tau_f, 1]); end
    end
    H_c = tf(den, conv(num, poly_F));
    H_d = c2d(H_c, d_val.Ts, 'tustin');
    [bd, ad] = tfdata(H_d, 'v');
    bd = bd / ad(1); ad = ad / ad(1);

    rel_hf = abs(squeeze(freqresp(H_d, pi / d_val.Ts))) / abs(dcgain(H_d));
    u_comp = filter(bd, ad, d_val.y) + u0_abs;

    rmse_cp = sqrt(mean((u_true - u_comp).^2));
    fit_cp  = (1 - norm(u_true - u_comp) / norm(u_true - mean(u_true))) * 100;

    fprintf('%-20s | ID:%5.1f%% | VAL:%5.1f%% | Kdc=%5.3f | tau=[%s]s | Z=[%s] | RelHF=%.2fx\n', ...
        lbl, fit_id, fit_val, K_dc, tau_str, z_str, rel_hf);
    fprintf('   -> Force VAL: Static RMSE=%.3f N (Fit %5.1f%%) | InvFilter RMSE=%.3f N (Fit %5.1f%%)\n', ...
        rmse_st, fit_st, rmse_cp, fit_cp);

    res.u_comp = u_comp; res.rmse_st = rmse_st; res.rmse_cp = rmse_cp;
    res.fit_st = fit_st; res.fit_cp = fit_cp;
end

function plot_res_pair(r1, r2, l1, l2, ttl)
    plot(r1.t, r1.u_true, 'k-', 'LineWidth', 1.6); hold on;
    plot(r1.t, r1.u_stat, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.3);
    lgd_entries = {'True Force', 'Static (dY/K_{dc})'};
    if r1.is_mp
        plot(r1.t, r1.u_comp, '-', 'Color', [0.76 0.14 0.22], 'LineWidth', 1.6);
        lgd_entries{end+1} = sprintf('%s (%.2fN)', l1, r1.rmse_cp);
    end
    if r2.is_mp
        plot(r2.t, r2.u_comp, '-', 'Color', [0.07 0.38 0.74], 'LineWidth', 1.6);
        lgd_entries{end+1} = sprintf('%s (%.2fN)', l2, r2.rmse_cp);
    end
    grid on; box on; xlim([r1.t(1), r1.t(end)]);
    xlabel('Time (s)', 'FontWeight', 'bold'); ylabel('Force u(t) (N)', 'FontWeight', 'bold');
    title(ttl, 'FontWeight', 'bold');
    legend(lgd_entries, 'Location', 'best');
end
