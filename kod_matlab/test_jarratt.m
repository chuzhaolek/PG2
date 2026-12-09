%% TEST_JARRATT Kompleksowy skrypt testujacy metode Jarratta w dziedzinie zespolonej.
%
% Skrypt przeprowadza pelna analize numeryczna metody Jarratta (4. rzedu) na
% 7 reprezentatywnych i trudnych wielomianach zespolonych, porownujac wyniki z
% wartosciami analitycznymi oraz funkcja wbudowana MATLAB-a `roots`.
%
% Zakres badan:
%   1. Porownanie dokladnosci (6 metryk) dla 7 wielomianow: complex128 (double)
%      vs complex64 (single) vs MATLAB `roots`.
%   2. Weryfikacja rzedu zbieznosci (EOC): Jarratt (p = 4) vs Newton (p = 2).
%   3. Analiza bledow zaokraglen ewaluacji: uogolniony schemat Hornera vs
%      ewaluacja naiwna (potegowa) oraz ograniczenie Adamsa/Highama.
%   4. Degradacja rzedu zbieznosci dla pierwiastkow wielokrotnych (m = 1..4).
%   5. Wielomiany zle uwarunkowane — wielomiany Wilkinsona W_10, W_15, W_20.
%   6. Wizualizacja fraktali Newtona-Jarratta (obszary i szybkosc zbieznosci):
%      Jarratt vs Newton, double vs single, pierwiastki wielokrotne i cykl 2.
%   7. Wplyw parametru tolerancji `tol` oraz porownanie czasu wykonania wersji
%      zwektoryzowanej z niezwektoryzowana (petla skalarna).
%
% Wszystkie wykresy sa automatycznie zapisywane w podfolderze `wykresy/`.
% Skrypt nie wymaga interakcji uzytkownika ani narzedzi symbolicznych.

clear;
clc;
close all;

out_dir = fullfile(pwd, 'wykresy');
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

fprintf('=========================================================================\n');
fprintf('  PROJEKT 1 (MN): METODA JARRATTA W DZIEDZINIE ZESPOLONEJ - TESTY\n');
fprintf('=========================================================================\n\n');

%% 1. DEFINICJA 7 PRZYPADKOW TESTOWYCH (WSPOLCZYNNIKI I ZERA ANALITYCZNE)
% Wielomiany budujemy z dokladnych zer funkcja `poly` (czysto numerycznie)
% lub bezposrednio przez jawne wspolczynniki.

cases = struct([]);

% P1: Dobrze uwarunkowany, pierwiastki zespolone jednokrotne: z^3 - 1
cases(1).name = 'P1: z^3 - 1';
cases(1).coeffs = [1, 0, 0, -1];
cases(1).exact_roots = [1; -0.5 + 1i*sqrt(3)/2; -0.5 - 1i*sqrt(3)/2];

% P2: Zespolone wspolczynniki a_k in C (brak symetrii sprzezonej)
r2 = [1 + 2i; -2 + 1i; -1 - 3i; 3 - 1i];
cases(2).name = 'P2: zespolone a_k (deg 4)';
cases(2).coeffs = poly(r2);
cases(2).exact_roots = r2;

% P3: Pierwiastek wielokrotny m = 3: (z - 1)^3 * (z + 2)
r3 = [1; 1; 1; -2];
cases(3).name = 'P3: (z-1)^3*(z+2)';
cases(3).coeffs = [1, -1, -3, 5, -2];
cases(3).exact_roots = r3;

% P4: Klaster bardzo bliskich pierwiastkow (quasi-wielokrotnosc, sep = 1e-3)
r4 = [1; 1.001; 1 + 0.001i; -2];
cases(4).name = 'P4: klaster (sep 1e-3)';
cases(4).coeffs = poly(r4);
cases(4).exact_roots = r4;

% P5: Wielomian Wilkinsona W_15(z) = prod_{k=1}^{15} (z - k)
r5 = (1:15).';
cases(5).name = 'P5: Wilkinson W_15';
cases(5).coeffs = poly(r5);
cases(5).exact_roots = r5;

% P6: Pierwiastek 6-krotny (z - 2)^6 (ekstremalne bledy zaokraglen)
r6 = 2 * ones(6, 1);
cases(6).name = 'P6: (z - 2)^6';
cases(6).coeffs = [1, -12, 60, -160, 240, -192, 64];
cases(6).exact_roots = r6;

% P7: Wielomian z cyklem przyciagajacym 0 <-> 1 dla Newtona: z^3 - 2z + 2
cases(7).name = 'P7: z^3 - 2z + 2';
cases(7).coeffs = [1, 0, -2, 2];
% Analityczny pierwiastek rzeczywisty (wzory Cardano dla z^3 - 2z + 2 = 0) + para sprzezona
disc_card = 1 - 8/27;
r7_real = nthroot(-1 + sqrt(disc_card), 3) + nthroot(-1 - sqrt(disc_card), 3);
disc7 = r7_real^2 - 4*(r7_real^2 - 2);
cases(7).exact_roots = [r7_real; (-r7_real + 1i*sqrt(-disc7))/2; (-r7_real - 1i*sqrt(-disc7))/2];

n_cases = numel(cases);

%% 2. EKSPERYMENT 1: POROWNANIE 7 PRZYPADKOW (DOUBLE VS SINGLE VS ROOTS)
fprintf('--- EKSPERYMENT 1: Porownanie 7 wielomianow (complex128 vs complex64 vs roots) ---\n');

case_names = cell(n_cases, 1);
err_abs_dbl = zeros(n_cases, 1);
err_rel_dbl = zeros(n_cases, 1);
res_dbl = zeros(n_cases, 1);
bwd_dbl = zeros(n_cases, 1);
rms_dbl = zeros(n_cases, 1);
iter_dbl = zeros(n_cases, 1);

err_abs_sgl = zeros(n_cases, 1);
err_rel_sgl = zeros(n_cases, 1);
res_sgl = zeros(n_cases, 1);
bwd_sgl = zeros(n_cases, 1);
iter_sgl = zeros(n_cases, 1);

err_abs_roots = zeros(n_cases, 1);
res_roots = zeros(n_cases, 1);
bwd_roots = zeros(n_cases, 1);

for i = 1:n_cases
    c = cases(i).coeffs;
    ze = cases(i).exact_roots;
    case_names{i} = cases(i).name;

    % Metoda Jarratta w precyzji double (complex128)
    [r_dbl, det_dbl] = jarratt_all_roots(c, 1e-13, 150, 'double', 28, true);
    m_dbl = compute_error_metrics(c, r_dbl, ze);

    % Metoda Jarratta w precyzji single (complex64)
    [r_sgl, det_sgl] = jarratt_all_roots(c, 1e-6, 150, 'single', 28, true);
    m_sgl = compute_error_metrics(c, r_sgl, ze);

    % Funkcja wbudowana MATLAB-a: roots()
    r_mat = roots(c);
    m_mat = compute_error_metrics(c, r_mat, ze);

    err_abs_dbl(i) = m_dbl.max_abs_err;
    err_rel_dbl(i) = m_dbl.max_rel_err;
    res_dbl(i) = m_dbl.max_residual;
    bwd_dbl(i) = m_dbl.max_backward_err;
    rms_dbl(i) = m_dbl.rms_abs_err;
    iter_dbl(i) = mean(double(det_dbl.iters_per_root));

    err_abs_sgl(i) = m_sgl.max_abs_err;
    err_rel_sgl(i) = m_sgl.max_rel_err;
    res_sgl(i) = m_sgl.max_residual;
    bwd_sgl(i) = m_sgl.max_backward_err;
    iter_sgl(i) = mean(double(det_sgl.iters_per_root));

    err_abs_roots(i) = m_mat.max_abs_err;
    res_roots(i) = m_mat.max_residual;
    bwd_roots(i) = m_mat.max_backward_err;
end

T1 = table(case_names, err_abs_dbl, err_rel_dbl, res_dbl, bwd_dbl, iter_dbl, ...
    err_abs_sgl, res_sgl, bwd_sgl, err_abs_roots, ...
    'VariableNames', {'Wielomian', 'MaxAbs_dbl', 'MaxRel_dbl', 'MaxRes_dbl', ...
    'MaxBwd_dbl', 'SrIter_dbl', 'MaxAbs_sgl', 'MaxRes_sgl', 'MaxBwd_sgl', 'MaxAbs_roots'});
disp(T1);

% Wykres 2: Porownanie precyzji complex64 vs complex128 vs roots()
h2 = figure('Color', 'w', 'Position', [80, 80, 1150, 480]);
subplot(1, 2, 1);
bar_data_abs = max([err_abs_dbl, err_abs_sgl, err_abs_roots], 1e-17);
b1 = bar(bar_data_abs);
set(gca, 'YScale', 'log', 'XTick', 1:n_cases, 'XTickLabel', {'P1','P2','P3','P4','P5','P6','P7'});
ylim([1e-17, 1e2]);
grid on;
ylabel('Maksymalny blad bezwzgledny |z - z^*|');
xlabel('Przypadek testowy');
title('Blad bezwzgledny: Jarratt (double/single) vs roots()');
legend(b1, {'Jarratt complex128', 'Jarratt complex64', 'MATLAB roots()'}, 'Location', 'northwest');

subplot(1, 2, 2);
bar_data_bwd = max([bwd_dbl, bwd_sgl, bwd_roots], 1e-17);
b2 = bar(bar_data_bwd);
set(gca, 'YScale', 'log', 'XTick', 1:n_cases, 'XTickLabel', {'P1','P2','P3','P4','P5','P6','P7'});
ylim([1e-17, 1e2]);
grid on;
ylabel('Maksymalny blad wsteczny \delta_b');
xlabel('Przypadek testowy');
title('Blad wsteczny (Adams): complex128 vs complex64 vs roots()');
legend(b2, {'Jarratt complex128', 'Jarratt complex64', 'MATLAB roots()'}, 'Location', 'northwest');
saveas(h2, fullfile(out_dir, 'fig2_precyzja_single_double.png'));

%% 3. EKSPERYMENT 2: EMPIRYCZNY RZAD ZBIEZNOSCI (JARRATT p=4 VS NEWTON p=2)
fprintf('\n--- EKSPERYMENT 2: Rzad zbieznosci (EOC) — Jarratt vs Newton ---\n');

z0_p1 = 1.6 + 0.9i;
[~, ~, ~, info_j1] = jarratt_method(cases(1).coeffs, z0_p1, 1e-15, 30, 'double', 'jarratt');
[~, ~, ~, info_n1] = jarratt_method(cases(1).coeffs, z0_p1, 1e-15, 30, 'double', 'newton');
m_j1 = compute_error_metrics(cases(1).coeffs, info_j1.history(end), cases(1).exact_roots, info_j1.history);
m_n1 = compute_error_metrics(cases(1).coeffs, info_n1.history(end), cases(1).exact_roots, info_n1.history);

z0_p2 = 0.5 + 1.4i;
[~, ~, ~, info_j2] = jarratt_method(cases(2).coeffs, z0_p2, 1e-15, 30, 'double', 'jarratt');
[~, ~, ~, info_n2] = jarratt_method(cases(2).coeffs, z0_p2, 1e-15, 30, 'double', 'newton');
m_j2 = compute_error_metrics(cases(2).coeffs, info_j2.history(end), cases(2).exact_roots, info_j2.history);
m_n2 = compute_error_metrics(cases(2).coeffs, info_n2.history(end), cases(2).exact_roots, info_n2.history);

fprintf('P1 (z^3 - 1):  Jarratt iter=%d, EOC=%.3f | Newton iter=%d, EOC=%.3f\n', ...
    numel(info_j1.history)-1, m_j1.eoc_estimate, numel(info_n1.history)-1, m_n1.eoc_estimate);
fprintf('P2 (deg 4 C):  Jarratt iter=%d, EOC=%.3f | Newton iter=%d, EOC=%.3f\n', ...
    numel(info_j2.history)-1, m_j2.eoc_estimate, numel(info_n2.history)-1, m_n2.eoc_estimate);

% Wykres 1: Zbieznosc bledu i EOC
h1 = figure('Color', 'w', 'Position', [80, 80, 1100, 450]);
subplot(1, 2, 1);
err_j1 = max(abs(info_j1.history - m_j1.z_exact), 1e-17);
err_n1 = max(abs(info_n1.history - m_n1.z_exact), 1e-17);
semilogy(0:numel(err_j1)-1, err_j1, '-o', 'LineWidth', 1.8, 'MarkerSize', 6); hold on;
semilogy(0:numel(err_n1)-1, err_n1, '--s', 'LineWidth', 1.8, 'MarkerSize', 6);
grid on;
xlabel('Numer iteracji k');
ylabel('Blad bezwzgledny |z_k - z^*|');
title('Zbieznosc dla P1: w_1(z) = z^3 - 1 (z_0 = 1.6 + 0.9i)');
legend(sprintf('Jarratt (EOC = %.2f)', m_j1.eoc_estimate), ...
       sprintf('Newton (EOC = %.2f)', m_n1.eoc_estimate), 'Location', 'southwest');

subplot(1, 2, 2);
err_j2 = max(abs(info_j2.history - m_j2.z_exact), 1e-17);
err_n2 = max(abs(info_n2.history - m_n2.z_exact), 1e-17);
semilogy(0:numel(err_j2)-1, err_j2, '-o', 'LineWidth', 1.8, 'MarkerSize', 6); hold on;
semilogy(0:numel(err_n2)-1, err_n2, '--s', 'LineWidth', 1.8, 'MarkerSize', 6);
grid on;
xlabel('Numer iteracji k');
ylabel('Blad bezwzgledny |z_k - z^*|');
title('Zbieznosc dla P2: wielomian ze wspolcz. w C (z_0 = 0.5 + 1.4i)');
legend(sprintf('Jarratt (EOC = %.2f)', m_j2.eoc_estimate), ...
       sprintf('Newton (EOC = %.2f)', m_n2.eoc_estimate), 'Location', 'southwest');
saveas(h1, fullfile(out_dir, 'fig1_zbieznosc_rzedy.png'));

%% 4. EKSPERYMENT 3: BLEDY ZAOKRAGLEN — UOGOLNIONY HORNER VS EWALUACJA NAIWNA
fprintf('\n--- EKSPERYMENT 3: Bledy zaokraglen ewaluacji — Horner vs naiwna ---\n');

% Wielomian (z - 2)^6 w otoczeniu pierwiastka z = 2
c_p6 = cases(6).coeffs;
dx = linspace(-0.08, 0.08, 601);
z_line = 2 + dx;
w_exact_p6 = dx .^ 6;
dw_exact_p6 = 6 * (dx .^ 5);

[w_h_dbl, dw_h_dbl, eb_dbl] = horner_eval(c_p6, z_line, 'double');
[w_h_sgl, dw_h_sgl, eb_sgl] = horner_eval(c_p6, z_line, 'single');
[w_n_dbl, dw_n_dbl] = naive_poly_eval(c_p6, z_line, 'double');
[w_n_sgl, dw_n_sgl] = naive_poly_eval(c_p6, z_line, 'single');

err_wh_dbl = abs(double(w_h_dbl) - w_exact_p6);
err_wn_dbl = abs(double(w_n_dbl) - w_exact_p6);
err_wh_sgl = abs(double(w_h_sgl) - w_exact_p6);
err_wn_sgl = abs(double(w_n_sgl) - w_exact_p6);

T3 = table({'Horner double'; 'Naiwna double'; 'Horner single'; 'Naiwna single'}, ...
    [max(err_wh_dbl); max(err_wn_dbl); max(err_wh_sgl); max(err_wn_sgl)], ...
    [mean(err_wh_dbl); mean(err_wn_dbl); mean(err_wh_sgl); mean(err_wn_sgl)], ...
    [max(abs(double(dw_h_dbl) - dw_exact_p6)); max(abs(double(dw_n_dbl) - dw_exact_p6)); ...
     max(abs(double(dw_h_sgl) - dw_exact_p6)); max(abs(double(dw_n_sgl) - dw_exact_p6))], ...
    'VariableNames', {'MetodaEwaluacji', 'MaxBlad_w', 'SrBlad_w', 'MaxBlad_dw'});
disp(T3);

h3 = figure('Color', 'w', 'Position', [80, 80, 1150, 460]);
subplot(1, 2, 1);
plot(z_line, real(double(w_h_sgl)), '-', 'LineWidth', 1.1); hold on;
plot(z_line, real(double(w_n_sgl)), ':', 'LineWidth', 1.1);
plot(z_line, w_exact_p6, 'k-', 'LineWidth', 1.8);
grid on;
xlabel('z (otoczenie z^* = 2)');
ylabel('w(z)');
title('Szum zaokraglen dla (z-2)^6 w precyzji single (complex64)');
legend('Horner (single)', 'Naiwna (single)', 'Dokladna (z-2)^6', 'Location', 'north');

subplot(1, 2, 2);
semilogy(z_line, max(err_wh_dbl, 1e-17), '-', 'LineWidth', 1.2); hold on;
semilogy(z_line, max(err_wn_dbl, 1e-17), '--', 'LineWidth', 1.0);
semilogy(z_line, double(eb_dbl), 'k-', 'LineWidth', 1.6);
semilogy(z_line, max(err_wh_sgl, 1e-17), '-', 'LineWidth', 1.2);
semilogy(z_line, double(eb_sgl), 'r--', 'LineWidth', 1.6);
grid on;
xlabel('z (otoczenie z^* = 2)');
ylabel('Blad bezwzgledny |w_{num}(z) - w_{dokl}(z)|');
title('Bledy ewaluacji i ograniczenie Adamsa/Highama');
legend('Horner (double)', 'Naiwna (double)', 'Ogr. Adamsa (double)', ...
       'Horner (single)', 'Ogr. Adamsa (single)', 'Location', 'east');
saveas(h3, fullfile(out_dir, 'fig3_horner_vs_naiwny.png'));

%% 5. EKSPERYMENT 4: DEGRADACJA RZEDU ZBIEZNOSCI DLA PIERWIASTKOW WIELOKROTNYCH
fprintf('\n--- EKSPERYMENT 4: Degradacja rzedu zbieznosci dla m = 1, 2, 3, 4 ---\n');

mults = 1:4;
eoc_m = zeros(numel(mults), 1);
rho_emp = zeros(numel(mults), 1);
rho_theo = zeros(numel(mults), 1);
it_m_dbl = zeros(numel(mults), 1);
err_m_dbl = zeros(numel(mults), 1);
err_m_sgl = zeros(numel(mults), 1);

h4 = figure('Color', 'w', 'Position', [80, 80, 1150, 460]);
z0_mult = 1.45 + 0.25i;

for idx = 1:numel(mults)
    m = mults(idx);
    r_vec = [ones(m, 1); -2];
    c_m = poly(r_vec);

    [rf_d, it_d, ~, inf_d] = jarratt_method(c_m, z0_mult, 1e-14, 80, 'double', 'jarratt');
    [rf_s, ~, ~, inf_s] = jarratt_method(c_m, z0_mult, 1e-6, 80, 'single', 'jarratt');

    mm_d = compute_error_metrics(c_m, rf_d, 1, inf_d.history);
    eoc_m(idx) = mm_d.eoc_estimate;
    it_m_dbl(idx) = it_d;
    err_m_dbl(idx) = abs(double(rf_d) - 1);
    err_m_sgl(idx) = abs(double(rf_s) - 1);

    % Teoretyczny wspolczynnik zbieznosci liniowej rho(m) dla metody Jarratta
    if m == 1
        rho_theo(idx) = 0;
        rho_emp(idx) = 0;
    else
        alpha_m = (1 - 2 / (3 * m))^(m - 1);
        rho_theo(idx) = abs(1 - (1 / (2 * m)) * (3 * alpha_m + 1) / (3 * alpha_m - 1));
        ed = abs(inf_d.history - 1);
        % Wyznaczenie empirycznej stalej rho w srodkowej fazie zbieznosci liniowej
        good = ed > 1e-3 & ed < 0.15;
        ed_g = ed(good);
        if numel(ed_g) >= 2
            ratios_lin = ed_g(2:end) ./ ed_g(1:end-1);
            rho_emp(idx) = median(ratios_lin);
        else
            rho_emp(idx) = NaN;
        end
    end

    subplot(1, 2, 1);
    ed_plot = max(abs(inf_d.history - 1), 1e-17);
    semilogy(0:numel(ed_plot)-1, ed_plot, '-o', 'LineWidth', 1.6, 'MarkerSize', 4); hold on;

    subplot(1, 2, 2);
    es_plot = max(abs(double(inf_s.history) - 1), 1e-10);
    semilogy(0:numel(es_plot)-1, es_plot, '-s', 'LineWidth', 1.6, 'MarkerSize', 4); hold on;
end

subplot(1, 2, 1);
grid on; xlabel('Iteracja k'); ylabel('|z_k - 1|');
title('Degradacja zbieznosci — double (complex128)');
legend('m = 1 (p = 4)', 'm = 2 (p = 1)', 'm = 3 (p = 1)', 'm = 4 (p = 1)', 'Location', 'northeast');

subplot(1, 2, 2);
grid on; xlabel('Iteracja k'); ylabel('|z_k - 1|');
title('Degradacja i plateau bledu — single (complex64)');
legend('m = 1', 'm = 2', 'm = 3', 'm = 4', 'Location', 'northeast');
saveas(h4, fullfile(out_dir, 'fig4_wielokrotne_degradacja.png'));

T4 = table(mults(:), eoc_m, rho_emp, rho_theo, it_m_dbl, err_m_dbl, err_m_sgl, ...
    'VariableNames', {'Krotnosc_m', 'EOC', 'Rho_emp', 'Rho_teor', 'Iter_dbl', 'Blad_dbl', 'Blad_sgl'});
disp(T4);

%% 6. EKSPERYMENT 5: WIELOMIAN WILKINSONA (W_10, W_15, W_20)
fprintf('\n--- EKSPERYMENT 5: Wielomiany Wilkinsona W_10, W_15, W_20 ---\n');

w_degs = [10, 15, 20];
for d = w_degs
    rw = (1:d).';
    cw = poly(rw);
    [rj_d, ~] = jarratt_all_roots(cw, 1e-13, 150, 'double', 32, true);
    [rj_s, ~] = jarratt_all_roots(cw, 1e-6, 150, 'single', 32, true);
    rm = roots(cw);

    mj_d = compute_error_metrics(cw, rj_d, rw);
    mj_s = compute_error_metrics(cw, rj_s, rw);
    mm = compute_error_metrics(cw, rm, rw);

    fprintf('W_%2d: max kappa = %.2e | Jarratt(dbl) maxErr=%.2e | Jarratt(sgl) maxErr=%.2e | roots() maxErr=%.2e\n', ...
        d, max(mj_d.cond_root), mj_d.max_abs_err, mj_s.max_abs_err, mm.max_abs_err);

    if d == 15
        mw15_d = mj_d; mw15_s = mj_s; mw15_m = mm;
    elseif d == 20
        mw20_d = mj_d; mw20_m = mm; rw20_j = rj_d; rw20_m = rm;
        % Klasyczna perturbacja Wilkinsona: zmiana jednego wspolczynnika a_19 o -2^(-23)
        cw_pert = cw;
        cw_pert(2) = cw_pert(2) - 2^(-23);
        [rw20_pert_j, ~] = jarratt_all_roots(cw_pert, 1e-13, 150, 'double', 36, true);
        rw20_pert_m = roots(cw_pert);
    end
end

h5 = figure('Color', 'w', 'Position', [80, 80, 1200, 450]);
subplot(1, 2, 1);
semilogy(1:15, mw15_d.cond_root, 'k-^', 'LineWidth', 1.6); hold on;
semilogy(1:15, max(mw15_d.abs_err, 1e-17), 'b-o', 'LineWidth', 1.5);
semilogy(1:15, max(mw15_s.abs_err, 1e-17), 'r--s', 'LineWidth', 1.5);
semilogy(1:15, max(mw15_m.abs_err, 1e-17), 'g:d', 'LineWidth', 1.5);
grid on;
xlabel('Indeks pierwiastka k (z^* = k)');
ylabel('Wartosc (skala log)');
title('Wielomian Wilkinsona W_{15}: uwarunkowanie \kappa(k) i bledy');
legend('\kappa(k)', 'Blad Jarratt (double)', 'Blad Jarratt (single)', 'Blad roots()', 'Location', 'east');

subplot(1, 2, 2);
plot(1:20, zeros(1, 20), 'ko', 'MarkerSize', 6, 'LineWidth', 1.3); hold on;
plot(real(rw20_pert_j), imag(rw20_pert_j), 'bx', 'MarkerSize', 8, 'LineWidth', 1.6);
plot(real(rw20_pert_m), imag(rw20_pert_m), 'r+', 'MarkerSize', 8, 'LineWidth', 1.4);
grid on;
xlabel('Re(z)'); ylabel('Im(z)');
title('Wilkinson W_{20} z perturbacja \delta a_{19} = -2^{-23}: ucieczka w C');
legend('Dokladne k = 1..20', 'Jarratt (double)', 'MATLAB roots()', 'Location', 'northwest');
saveas(h5, fullfile(out_dir, 'fig5_wilkinson_uwarunkowanie.png'));

%% 7. EKSPERYMENT 6: FRAKTALE NEWTONA-JARRATTA (OBSZARY I SZYBKOSC ZBIEZNOSCI)
fprintf('\n--- EKSPERYMENT 6: Generacja fraktali Newtona-Jarratta ---\n');

grid_n = 400;

% 6a. P1 (z^3 - 1): Jarratt vs Newton (double)
[fd_j3, ~] = jarratt_fractal(cases(1).coeffs, [-2, 2], [-2, 2], grid_n, 1e-10, 40, 'double', 'jarratt', false);
[fd_n3, ~] = jarratt_fractal(cases(1).coeffs, [-2, 2], [-2, 2], grid_n, 1e-10, 40, 'double', 'newton', false);
fprintf('Fraktal z^3-1: Jarratt (sr. iter=%.2f, zbiezn.=%.2f%%) vs Newton (sr. iter=%.2f, zbiezn.=%.2f%%)\n', ...
    fd_j3.mean_iters, fd_j3.conv_rate, fd_n3.mean_iters, fd_n3.conv_rate);

h6 = figure('Color', 'w', 'Position', [50, 50, 1100, 900]);
plot_2x2_fractal_comparison(fd_j3, fd_n3, 40, 'Jarratt (4. rzedu)', 'Newton (2. rzedu)');
saveas(h6, fullfile(out_dir, 'fig6_fraktal_z3_jarratt_vs_newton.png'));

% 6b. P2 (zespolone a_k) i P4 (klaster 1e-3): double vs single
[fd_p2, ~] = jarratt_fractal(cases(2).coeffs, [-4, 4], [-4, 4], grid_n, 1e-10, 40, 'double', 'jarratt', false);
[fd_p4_d, ~] = jarratt_fractal(cases(4).coeffs, [0.996, 1.005], [-0.004, 0.005], grid_n, 1e-11, 50, 'double', 'jarratt', false);
[fd_p4_s, ~] = jarratt_fractal(cases(4).coeffs, [0.996, 1.005], [-0.004, 0.005], grid_n, 1e-6, 50, 'single', 'jarratt', false);
fprintf('Klaster P4 (zoom): double zbiezn.=%.2f%% (sr. %.2f) | single zbiezn.=%.2f%% (sr. %.2f)\n', ...
    fd_p4_d.conv_rate, fd_p4_d.mean_iters, fd_p4_s.conv_rate, fd_p4_s.mean_iters);

h7 = figure('Color', 'w', 'Position', [50, 50, 1250, 420]);
subplot(1, 3, 1); render_basin_axes(fd_p2, 40, 'P2: zespolone a_k (Jarratt double)');
subplot(1, 3, 2); render_basin_axes(fd_p4_d, 50, 'P4 klaster (zoom): complex128 (double)');
subplot(1, 3, 3); render_basin_axes(fd_p4_s, 50, 'P4 klaster (zoom): complex64 (single)');
saveas(h7, fullfile(out_dir, 'fig7_fraktal_z4_single_vs_double.png'));

% 6c. Przypadki trudne: P7 (z^3 - 2z + 2, cykl 2 Newtona vs Jarratt) oraz P3 ((z-1)^3(z+2))
[fd_p7_n, ~] = jarratt_fractal(cases(7).coeffs, [-2.5, 2.5], [-2.5, 2.5], grid_n, 1e-10, 50, 'double', 'newton', false);
[fd_p7_j, ~] = jarratt_fractal(cases(7).coeffs, [-2.5, 2.5], [-2.5, 2.5], grid_n, 1e-10, 50, 'double', 'jarratt', false);
[fd_p3_j, ~] = jarratt_fractal(cases(3).coeffs, [-3, 2.5], [-2.5, 2.5], grid_n, 1e-10, 50, 'double', 'jarratt', false);
fprintf('P7 (z^3-2z+2): Newton zbiezn.=%.2f%% | Jarratt zbiezn.=%.2f%%\n', fd_p7_n.conv_rate, fd_p7_j.conv_rate);

h8 = figure('Color', 'w', 'Position', [50, 50, 1250, 420]);
subplot(1, 3, 1); render_basin_axes(fd_p7_n, 50, sprintf('P7: Newton (zbiezn. %.1f%%, cykl 0<->1)', fd_p7_n.conv_rate));
subplot(1, 3, 2); render_basin_axes(fd_p7_j, 50, sprintf('P7: Jarratt (zbiezn. %.1f%%)', fd_p7_j.conv_rate));
subplot(1, 3, 3); render_basin_axes(fd_p3_j, 50, sprintf('P3: (z-1)^3(z+2) Jarratt (sr. %.1f iter)', fd_p3_j.mean_iters));
saveas(h8, fullfile(out_dir, 'fig8_fraktal_cykl_i_wielokrotny.png'));

%% 8. EKSPERYMENT 7: WPLYW PARAMETRU TOL ORAZ BENCHMARK WEKTORYZACJI
fprintf('\n--- EKSPERYMENT 7: Wplyw tolerancji tol i benchmark wektoryzacji ---\n');

tols = logspace(-2, -15, 14);
err_tol_p1 = zeros(size(tols));
iter_tol_p1 = zeros(size(tols));
err_tol_p3 = zeros(size(tols));
iter_tol_p3 = zeros(size(tols));

for t = 1:numel(tols)
    [r_t1, it_t1] = jarratt_method(cases(1).coeffs, 1.6 + 0.9i, tols(t), 100, 'double');
    err_tol_p1(t) = max(abs(r_t1 - 1), 1e-17);
    iter_tol_p1(t) = double(it_t1);

    [r_t3, it_t3] = jarratt_method(cases(3).coeffs, 1.45 + 0.25i, tols(t), 200, 'double');
    err_tol_p3(t) = max(abs(r_t3 - 1), 1e-17);
    iter_tol_p3(t) = double(it_t3);
end

% Benchmark: wersja zwektoryzowana vs petla skalarna (niezwektoryzowana)
sizes = [50, 100, 200, 300];
t_vec = zeros(size(sizes));
t_loop = zeros(size(sizes));

for s = 1:numel(sizes)
    ns = sizes(s);
    xg = linspace(-2, 2, ns);
    [Xg, Yg] = meshgrid(xg, xg);
    Zg = Xg + 1i * Yg;

    t0 = tic;
    [~, ~] = jarratt_method(cases(1).coeffs, Zg, 1e-10, 30, 'double');
    t_vec(s) = toc(t0);

    t0 = tic;
    Z_out_loop = complex(zeros(ns, ns));
    for r_i = 1:ns
        for c_i = 1:ns
            [Z_out_loop(r_i, c_i)] = jarratt_scalar_loop(cases(1).coeffs, Zg(r_i, c_i), 1e-10, 30);
        end
    end
    t_loop(s) = toc(t0);
end

T5 = table(sizes(:), (sizes(:).^2), t_vec(:), t_loop(:), (t_loop(:) ./ t_vec(:)), ...
    'VariableNames', {'Siatka_N', 'LiczbaPunktow', 'CzasWektor_s', 'CzasPetla_s', 'Przyspieszenie'});
disp(T5);

h9 = figure('Color', 'w', 'Position', [80, 80, 1150, 460]);
subplot(1, 2, 1);
loglog(tols, err_tol_p1, '-o', 'LineWidth', 1.6); hold on;
loglog(tols, err_tol_p3, '--s', 'LineWidth', 1.6);
loglog(tols, tols, 'k:', 'LineWidth', 1.2);
set(gca, 'XDir', 'reverse');
grid on;
xlabel('Zadana tolerancja tol');
ylabel('Osiagniety blad bezwzgledny |z - z^*|');
title('Wplyw parametru tol na blad koncowy (double)');
legend('P1: pierwiastek prosty', 'P3: pierwiastek m=3', 'Linia y = tol', 'Location', 'southwest');

subplot(1, 2, 2);
loglog(sizes.^2, t_vec, '-o', 'LineWidth', 1.8); hold on;
loglog(sizes.^2, t_loop, '--s', 'LineWidth', 1.8);
grid on;
xlabel('Liczba punktow startowych N^2');
ylabel('Czas obliczen [s]');
title('Wektoryzacja vs petla skalarna (fraktal z^3 - 1)');
legend('Wersja zwektoryzowana', 'Wersja z podwojna petla', 'Location', 'northwest');
saveas(h9, fullfile(out_dir, 'fig9_parametry_i_wektoryzacja.png'));

fprintf('\nZakonczono wszystkie testy. Wykresy zapisano w katalogu: %s\n', out_dir);

%% FUNKCJE POMOCNICZE LOKALNE (DO POROWNAN W SKRYPCIE TESTOWYM)

function [w, dw] = naive_poly_eval(coeffs, z, precision)
% NAIVE_POLY_EVAL Naiwna ewaluacja wielomianu sum(a_k * z^k) (do porownan z Hornerem).
    if strcmpi(precision, 'single')
        c = complex(single(real(coeffs)), single(imag(coeffs)));
        z = complex(single(real(z)), single(imag(z)));
        cls = 'single';
    else
        c = complex(double(real(coeffs)), double(imag(coeffs)));
        z = complex(double(real(z)), double(imag(z)));
        cls = 'double';
    end
    n = numel(c) - 1;
    w = complex(zeros(size(z), cls), zeros(size(z), cls));
    dw = complex(zeros(size(z), cls), zeros(size(z), cls));
    for idx = 1:(n + 1)
        p = n - idx + 1;
        w = w + c(idx) .* (z .^ p);
        if p >= 1
            dw = dw + cast(p, cls) * c(idx) .* (z .^ (p - 1));
        end
    end
end

function z = jarratt_scalar_loop(coeffs, z0, tol, max_iter)
% JARRATT_SCALAR_LOOP Niezwektoryzowana (skalarna) wersja Jarratta do benchmarku.
    z = complex(double(real(z0)), double(imag(z0)));
    c = complex(double(real(coeffs)), double(imag(coeffs)));
    n = numel(c);
    for k = 1:max_iter
        w = c(1); dw = 0;
        for j = 2:n
            dw = dw * z + w;
            w = w * z + c(j);
        end
        if abs(dw) < 1e-300, break; end
        u = w / dw;
        y = z - (2/3) * u;
        wy = c(1); dwy = 0;
        for j = 2:n
            dwy = dwy * y + wy;
            wy = wy * y + c(j);
        end
        denom = 3 * dwy - dw;
        if abs(denom) < 1e-300, break; end
        step = 0.5 * ((3 * dwy + dw) / denom) * u;
        z = z - step;
        if abs(step) <= tol * max(1, abs(z)), break; end
    end
end

function render_basin_axes(fd, max_iter, ttl)
% RENDER_BASIN_AXES Rysuje fraktal basenow przyciagania na biezacych osiach.
    n_roots = max(1, numel(fd.unique_roots));
    base_colors = lines(max(n_roots, 7));
    [rows, cols] = size(fd.root_idx);
    rgb = zeros(rows, cols, 3);
    shade = 1 - 0.65 * min(double(fd.iters) / max(1, double(max_iter)), 1);
    for r = 1:n_roots
        mask = (fd.root_idx == r);
        for ch = 1:3
            layer = rgb(:, :, ch);
            layer(mask) = base_colors(r, ch) * shade(mask);
            rgb(:, :, ch) = layer;
        end
    end
    image(fd.x, fd.y, rgb);
    set(gca, 'YDir', 'normal');
    hold on;
    plot(real(fd.unique_roots), imag(fd.unique_roots), 'wo', ...
        'MarkerFaceColor', 'k', 'MarkerSize', 5, 'LineWidth', 1.1);
    hold off;
    axis equal;
    xlim([fd.x(1), fd.x(end)]);
    ylim([fd.y(1), fd.y(end)]);
    xlabel('Re(z)'); ylabel('Im(z)');
    title(ttl);
end

function plot_2x2_fractal_comparison(fd1, fd2, max_iter, name1, name2)
% PLOT_2X2_FRACTAL_COMPARISON Porownuje baseny i mapy iteracji dwoch metod.
    subplot(2, 2, 1);
    render_basin_axes(fd1, max_iter, sprintf('%s — obszary zbieznosci (sr. %.2f iter)', name1, fd1.mean_iters));
    subplot(2, 2, 2);
    imagesc(fd1.x, fd1.y, double(fd1.iters)); set(gca, 'YDir', 'normal');
    if exist('turbo', 'file'), colormap(gca, 'turbo'); else, colormap(gca, 'parula'); end
    caxis([0, max_iter]); cb = colorbar; cb.Label.String = 'Iteracje';
    axis equal tight; xlabel('Re(z)'); ylabel('Im(z)');
    title(sprintf('%s — szybkosc zbieznosci', name1));

    subplot(2, 2, 3);
    render_basin_axes(fd2, max_iter, sprintf('%s — obszary zbieznosci (sr. %.2f iter)', name2, fd2.mean_iters));
    subplot(2, 2, 4);
    imagesc(fd2.x, fd2.y, double(fd2.iters)); set(gca, 'YDir', 'normal');
    if exist('turbo', 'file'), colormap(gca, 'turbo'); else, colormap(gca, 'parula'); end
    caxis([0, max_iter]); cb = colorbar; cb.Label.String = 'Iteracje';
    axis equal tight; xlabel('Re(z)'); ylabel('Im(z)');
    title(sprintf('%s — szybkosc zbieznosci', name2));
end
