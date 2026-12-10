%% MAIN Glowny skrypt testujacy metode Jarratta dla 6 wielomianow w C.
% Uruchomienie: wpisac `main` w oknie Command Window w folderze z plikami.
% Skrypt porownuje metode Jarratta (double/complex128 i single/complex64) z
% funkcja wbudowana roots() oraz zerami analitycznymi w 4 metrykach (blad
% bezwzgledny, wzgledny, rezydualny oraz empiryczny rzad zbieznosci EOC),
% generuje tabele w konsoli i zapisuje wykresy w podfolderze `wykresy/`.

clear; clc; close all;
if ~exist('wykresy', 'dir'), mkdir('wykresy'); end

%% 1. Definicja 6 przypadkow testowych (P1 - P6)
r2 = [1+1i; -2+1i; -1-2i; 2-1i];
r4 = [1; 1.001; 1+0.001i; -2];

cases = {
    'P1: z^3 - 1',              [1, 0, 0, -1],                   [1; -0.5+1i*sqrt(3)/2; -0.5-1i*sqrt(3)/2];
    'P2: zespolone a_k',        poly(r2),                        r2;
    'P3: (z-1)^3*(z+2)',        [1, -1, -3, 5, -2],              [1; 1; 1; -2];
    'P4: klaster (1e-3)',       poly(r4),                        r4;
    'P5: Wilkinson W_15',       poly(1:15),                      (1:15).';
    'P6: (z-2)^6',              [1, -12, 60, -160, 240, -192, 64], 2*ones(6, 1)
};

%% 2. Porownanie 6 przypadkow: double vs single vs MATLAB roots()
n_cases = size(cases, 1);
err_abs_d = zeros(n_cases, 1); err_rel_d = zeros(n_cases, 1); res_d = zeros(n_cases, 1);
err_abs_s = zeros(n_cases, 1); res_s = zeros(n_cases, 1);
err_abs_r = zeros(n_cases, 1); it_d = zeros(n_cases, 1);

for i = 1:n_cases
    c = cases{i, 2}; ze = cases{i, 3};
    [rd, itd] = jarratt_all_roots(c, 1e-13, 150, 'double');
    [rs, ~]   = jarratt_all_roots(c, 1e-6, 150, 'single');
    rm        = roots(c);

    [err_abs_d(i), err_rel_d(i), res_d(i)] = calc_errors(c, rd, ze);
    [err_abs_s(i), ~,            res_s(i)] = calc_errors(c, rs, ze);
    [err_abs_r(i), ~,            ~       ] = calc_errors(c, rm, ze);
    it_d(i) = mean(double(itd));
end

T1 = table(cases(:,1), err_abs_d, err_rel_d, res_d, it_d, err_abs_s, res_s, err_abs_r, ...
    'VariableNames', {'Wielomian','BladAbs_dbl','BladWzg_dbl','Rezyduum_dbl','SrIter_dbl','BladAbs_sgl','Rezyduum_sgl','BladAbs_roots'});
disp('=== TABELA 1: Porownanie 6 przypadkow testowych ===');
disp(T1);

% Wykres 2: Porownanie bledow single vs double vs roots()
h = figure('Color', 'w', 'Position', [100, 100, 950, 400]);
subplot(1, 2, 1);
bar(max([err_abs_d, err_abs_s, err_abs_r], 1e-17));
set(gca, 'YScale', 'log', 'XTickLabel', {'P1','P2','P3','P4','P5','P6'});
grid on; ylabel('Maks. blad bezwzgledny |z - z^*|'); xlabel('Przypadek');
title('Blad bezwzgledny: double vs single vs roots()');
legend('Jarratt double', 'Jarratt single', 'MATLAB roots()', 'Location', 'northwest');

subplot(1, 2, 2);
bar(max([res_d, res_s], 1e-17));
set(gca, 'YScale', 'log', 'XTickLabel', {'P1','P2','P3','P4','P5','P6'});
grid on; ylabel('Maks. blad rezydualny |w(z)|'); xlabel('Przypadek');
title('Blad rezydualny: complex128 vs complex64');
legend('Jarratt double', 'Jarratt single', 'Location', 'northwest');
saveas(h, fullfile('wykresy', 'fig2_single_vs_double.png'));

%% 3. Rzad zbieznosci (Jarratt vs Newton) i degradacja dla pierwiastkow wielokrotnych
[~, ~, ~, hj] = jarratt_method([1, 0, 0, -1], 1.6 + 0.9i, 1e-15, 30, 'double', 'jarratt');
[~, ~, ~, hn] = jarratt_method([1, 0, 0, -1], 1.6 + 0.9i, 1e-15, 30, 'double', 'newton');
fprintf('P1 (z^3-1): Jarratt EOC = %.2f (%d iter) | Newton EOC = %.2f (%d iter)\n', ...
    calc_eoc(hj, 1), numel(hj)-1, calc_eoc(hn, 1), numel(hn)-1);

h = figure('Color', 'w', 'Position', [100, 100, 1000, 420]);
subplot(1, 2, 1);
semilogy(0:numel(hj)-1, max(abs(hj-1), 1e-17), '-o', 'LineWidth', 1.6); hold on;
semilogy(0:numel(hn)-1, max(abs(hn-1), 1e-17), '--s', 'LineWidth', 1.6);
grid on; xlabel('Iteracja k'); ylabel('|z_k - 1|');
title('Szybkosc zbieznosci dla z^3 - 1');
legend(sprintf('Jarratt (EOC=%.2f)', calc_eoc(hj, 1)), sprintf('Newton (EOC=%.2f)', calc_eoc(hn, 1)));

subplot(1, 2, 2);
for m = 1:3
    cm = poly([ones(1, m), -2]);
    [~, ~, ~, hm] = jarratt_method(cm, 1.45 + 0.25i, 1e-14, 60, 'double', 'jarratt');
    semilogy(0:numel(hm)-1, max(abs(hm-1), 1e-17), '-o', 'LineWidth', 1.5, 'MarkerSize', 4); hold on;
    fprintf('Wielokrotnosc m = %d: EOC = %.2f, iter = %d, blad koncowy = %.2e\n', ...
        m, calc_eoc(hm, 1), numel(hm)-1, abs(hm(end)-1));
end
grid on; xlabel('Iteracja k'); ylabel('|z_k - 1|');
title('Degradacja zbieznosci dla (z-1)^m(z+2)');
legend('m = 1 (rzad 4)', 'm = 2 (liniowa)', 'm = 3 (liniowa)');
saveas(h, fullfile('wykresy', 'fig1_zbieznosc_i_wielokrotne.png'));

%% 4. Bledy zaokraglen: uogolniony schemat Hornera vs ewaluacja naiwna na (z-2)^6
z_vec = linspace(1.92, 2.08, 501);
c6 = cases{6, 2};
w_ex = (z_vec - 2).^6;

[wh_d, ~] = horner_eval(c6, z_vec, 'double');
[wh_s, ~] = horner_eval(c6, z_vec, 'single');
wn_d = naive_eval(c6, z_vec, 'double');
wn_s = naive_eval(c6, z_vec, 'single');

fprintf('\nHorner vs naiwna na (z-2)^6:\n');
fprintf('  double: maks. blad Horner = %.2e | naiwna = %.2e\n', max(abs(wh_d - w_ex)), max(abs(wn_d - w_ex)));
fprintf('  single: maks. blad Horner = %.2e | naiwna = %.2e\n', max(abs(double(wh_s) - w_ex)), max(abs(double(wn_s) - w_ex)));

h = figure('Color', 'w', 'Position', [100, 100, 1000, 400]);
subplot(1, 2, 1);
plot(z_vec, real(double(wh_s)), '-', z_vec, real(double(wn_s)), ':', z_vec, w_ex, 'k-', 'LineWidth', 1.2);
grid on; xlabel('z'); ylabel('w(z)');
title('Szum zaokraglen dla (z-2)^6 w precyzji single');
legend('Horner (single)', 'Naiwna (single)', 'Dokladna (z-2)^6');

subplot(1, 2, 2);
semilogy(z_vec, max(abs(wh_d - w_ex), 1e-17), '-', z_vec, max(abs(wn_d - w_ex), 1e-17), '--', ...
         z_vec, max(abs(double(wh_s) - w_ex), 1e-17), '-', 'LineWidth', 1.1);
grid on; xlabel('z'); ylabel('|w_{num}(z) - w(z)|');
title('Bledy bezwzgledne ewaluacji');
legend('Horner (double)', 'Naiwna (double)', 'Horner (single)', 'Location', 'east');
saveas(h, fullfile('wykresy', 'fig3_horner_vs_naiwny.png'));

%% 5. Wielomian Wilkinsona W_15 i perturbacja W_20
c15 = poly(1:15); r15 = (1:15).';
[r15_d, ~] = jarratt_all_roots(c15, 1e-13, 150, 'double');
[r15_s, ~] = jarratt_all_roots(c15, 1e-6, 150, 'single');
r15_m = roots(c15);

c20_pert = poly(1:20);
c20_pert(2) = c20_pert(2) - 2^(-23); % zmiana a_19 o 1 bit precyzji single
[r20_j, ~] = jarratt_all_roots(c20_pert, 1e-13, 150, 'double');
r20_m = roots(c20_pert);

h = figure('Color', 'w', 'Position', [100, 100, 1000, 400]);
subplot(1, 2, 1);
semilogy(1:15, abs(match_roots(r15_d, r15) - r15), '-o', ...
         1:15, abs(match_roots(r15_s, r15) - r15), '--s', ...
         1:15, abs(match_roots(r15_m, r15) - r15), ':d', 'LineWidth', 1.4);
grid on; xlabel('Pierwiastek k'); ylabel('|z_k - k|');
title('Wielomian Wilkinsona W_{15}: bledy pierwiastkow');
legend('Jarratt double', 'Jarratt single', 'MATLAB roots()', 'Location', 'northwest');

subplot(1, 2, 2);
plot(1:20, zeros(1,20), 'ko', real(r20_j), imag(r20_j), 'bx', real(r20_m), imag(r20_m), 'r+', 'MarkerSize', 7);
grid on; xlabel('Re(z)'); ylabel('Im(z)');
title('Wilkinson W_{20} z perturbacja \delta a_{19} = -2^{-23}');
legend('Dokladne k=1..20', 'Jarratt (double)', 'MATLAB roots()', 'Location', 'northwest');
saveas(h, fullfile('wykresy', 'fig4_wilkinson.png'));

%% 6. Fraktale Newtona-Jarratta (z^3 - 1 oraz klaster P4: double vs single)
[~, it_j3, ~, mi_j3] = jarratt_fractal([1,0,0,-1], [-2,2], [-2,2], 350, 1e-10, 40, 'double', 'jarratt', true);
saveas(gcf, fullfile('wykresy', 'fig5_fraktal_z3_jarratt.png'));
[~, it_n3, ~, mi_n3] = jarratt_fractal([1,0,0,-1], [-2,2], [-2,2], 350, 1e-10, 40, 'double', 'newton', true);
saveas(gcf, fullfile('wykresy', 'fig6_fraktal_z3_newton.png'));
fprintf('\nFraktal z^3-1: Jarratt sr. %.2f iter. vs Newton sr. %.2f iter.\n', mi_j3, mi_n3);

%% 7. Porownanie wydajnosci: wersja zwektoryzowana vs petla (dla siatki 100x100)
xg = linspace(-2, 2, 100); [Xg, Yg] = meshgrid(xg, xg); Zg = Xg + 1i*Yg;
tic; jarratt_method([1,0,0,-1], Zg, 1e-10, 30, 'double'); t_vec = toc;
tic;
for r = 1:100
    for col = 1:100
        jarratt_method([1,0,0,-1], Zg(r, col), 1e-10, 30, 'double');
    end
end
t_loop = toc;
fprintf('Benchmark (100x100 pkt): wektoryzacja = %.3f s | petla = %.3f s (przyspieszenie %.1fx)\n', ...
    t_vec, t_loop, t_loop / t_vec);

%% Funkcje pomocnicze skryptu testujacego
function [max_abs, max_rel, max_res] = calc_errors(c, za, ze)
    za = match_roots(double(za), double(ze));
    abs_e = abs(za - double(ze));
    max_abs = max(abs_e);
    max_rel = max(abs_e ./ max(abs(double(ze)), 1e-15));
    [w_val, ~] = horner_eval(double(c), za, 'double');
    max_res = max(abs(w_val));
end

function matched = match_roots(za, ze)
    % Proste dopasowanie pierwiastkow 1-do-1 po najmniejszej odleglosci
    n = numel(ze);
    matched = zeros(n, 1);
    used = false(n, 1);
    for j = 1:n
        d = abs(za - ze(j));
        d(used) = Inf;
        [~, idx] = min(d);
        matched(j) = za(idx);
        used(idx) = true;
    end
end

function p = calc_eoc(hist, z_exact)
    % Empiryczny rzad zbieznosci przed osiagnieciem szumu maszynowego
    e = abs(double(hist) - z_exact);
    e = e(e > 1e-14);
    k_end = numel(e);
    for k = 2:numel(e)
        if e(k) >= 0.99 * e(k-1), k_end = k - 1; break; end
    end
    e = e(1:k_end);
    if numel(e) >= 4
        ratios = log(e(3:end) ./ e(2:end-1)) ./ log(e(2:end-1) ./ e(1:end-2));
        ratios = ratios(isfinite(ratios));
        if numel(e) > 5, p = median(ratios); else, p = ratios(end); end
    elseif numel(e) == 3
        p = log(e(3) / e(2)) / log(e(2) / e(1));
    else
        p = NaN;
    end
end

function w = naive_eval(c, z, prec)
    c = cast(c, prec); z = cast(z, prec);
    n = numel(c) - 1;
    w = zeros(size(z), prec);
    for k = 1:(n+1)
        w = w + c(k) .* (z .^ (n - k + 1));
    end
end
