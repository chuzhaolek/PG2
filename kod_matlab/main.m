%% MAIN Glowny skrypt testujacy metode Jarratta w dziedzinie zespolonej.
% Uruchomienie: wpisac `main` w Command Window (w folderze z plikami .m).
% Skrypt bada 6 wielomianow (P1-P6), wyznaczajac wybrane miejsce zerowe
% metoda Jarratta (w precyzji double i single) i porownujac wyniki z zerem
% dokladnym oraz z funkcja wbudowana MATLAB-a roots() w 3 metrykach:
%   1. blad bezwzgledny |z - z*|
%   2. blad wzgledny    |z - z*| / |z*|
%   3. blad rezydualny  |w(z)|

clear; clc; close all;
if ~exist('wykresy', 'dir'), mkdir('wykresy'); end

%% KROK 1: Definiujemy 6 wielomianow testowych (wspolczynniki, punkt startowy z0, dokladne zero)
r2 = [1+1i; -2+1i; -1-2i; 2-1i];                % zera wielomianu o zespolonych a_k
r4 = [1; 1.001; 1+0.001i; -2];                  % 3 bardzo bliskie zera (klaster 1e-3)

nazwy  = {'P1: z^3 - 1'; 'P2: zespolone a_k'; 'P3: (z-1)^3*(z+2)'; ...
          'P4: klaster (1e-3)'; 'P5: Wilkinson W_15'; 'P6: (z-2)^6'};
wsp    = {[1, 0, 0, -1]; poly(r2); [1, -1, -3, 5, -2]; ...
          poly(r4); poly(1:15); [1, -12, 60, -160, 240, -192, 64]};
starty = [-0.3+1.2i; 1.4+1.3i; 1.45+0.25i; 1.0005+0.002i; 11.2+0.1i; 2.4+0.2i];
zera_d = [-0.5+1i*sqrt(3)/2; 1+1i; 1; 1+0.001i; 11; 2];

%% KROK 2: Porownanie 6 wielomianow (Jarratt double vs single vs MATLAB roots)
blad_abs_d = zeros(6, 1); blad_wzg_d = zeros(6, 1); rezyduum_d = zeros(6, 1);
blad_abs_s = zeros(6, 1); blad_wzg_s = zeros(6, 1); rezyduum_s = zeros(6, 1);
blad_abs_r = zeros(6, 1);

for i = 1:6
    c = wsp{i}; z0 = starty(i); ze = zera_d(i);

    % Wyznaczamy jedno miejsce zerowe w double i single oraz bierzemy najblizsze z roots()
    [zd, ~] = jarratt_method(c, z0, 1e-13, 150, 'double');
    [zs, ~] = jarratt_method(c, z0, 1e-6,  150, 'single');
    r_mat = roots(c);
    [~, idx] = min(abs(r_mat - ze));            % odpowiadajace zero z MATLAB roots()
    zr = r_mat(idx);

    % Liczymy 3 metryki: blad bezwzgledny, wzgledny i rezydualny |w(z)|
    blad_abs_d(i) = abs(double(zd) - ze);
    blad_wzg_d(i) = blad_abs_d(i) / abs(ze);
    [wd, ~]       = horner_eval(c, double(zd), 'double');
    rezyduum_d(i) = abs(wd);

    blad_abs_s(i) = abs(double(zs) - ze);
    blad_wzg_s(i) = blad_abs_s(i) / abs(ze);
    [ws, ~]       = horner_eval(c, double(zs), 'double');
    rezyduum_s(i) = abs(ws);

    blad_abs_r(i) = abs(zr - ze);
end

% Wyswietlamy tabele wynikow w konsoli (3 metryki: bezwzgledny, wzgledny, rezydualny)
T = table(nazwy, blad_abs_d, blad_wzg_d, rezyduum_d, blad_abs_s, blad_wzg_s, rezyduum_s, blad_abs_r, ...
    'VariableNames', {'Wielomian','BladAbs_dbl','BladWzg_dbl','Rezyduum_dbl', ...
                      'BladAbs_sgl','BladWzg_sgl','Rezyduum_sgl','BladAbs_roots'});
disp('=== TABELA POROWNAWCZA (6 wielomianow) ===');
disp(T);

% Wykres 1: Porownanie bledow double vs single vs roots()
figure('Color', 'w', 'Position', [100, 100, 950, 380]);
subplot(1, 2, 1);
bar(max([blad_abs_d, blad_abs_s, blad_abs_r], 1e-17));
set(gca, 'YScale', 'log', 'XTickLabel', {'P1','P2','P3','P4','P5','P6'});
grid on; xlabel('Przypadek testowy'); ylabel('Blad bezwzgledny |z - z^*|');
title('Blad bezwzgledny: double vs single vs roots()');
legend('Jarratt double', 'Jarratt single', 'MATLAB roots()', 'Location', 'northwest');

subplot(1, 2, 2);
bar(max([rezyduum_d, rezyduum_s], 1e-17));
set(gca, 'YScale', 'log', 'XTickLabel', {'P1','P2','P3','P4','P5','P6'});
grid on; xlabel('Przypadek testowy'); ylabel('Blad rezydualny |w(z)|');
title('Blad rezydualny: complex128 vs complex64');
legend('Jarratt double', 'Jarratt single', 'Location', 'northwest');
saveas(gcf, fullfile('wykresy', 'fig_porownanie_precyzji.png'));

%% KROK 3: Szybkosc zbieznosci (Jarratt vs Newton) i degradacja dla pierwiastkow wielokrotnych
[~, it_j, hj] = jarratt_method([1,0,0,-1], 1.6+0.9i, 1e-15, 30, 'double', 'jarratt');
[~, it_n, hn] = jarratt_method([1,0,0,-1], 1.6+0.9i, 1e-15, 30, 'double', 'newton');
fprintf('z^3 - 1: Jarratt = %d iteracji | Newton = %d iteracji\n', it_j, it_n);

figure('Color', 'w', 'Position', [100, 100, 950, 380]);
subplot(1, 2, 1);                       % lewy panel: Jarratt (rzad 4) vs Newton (rzad 2)
semilogy(0:numel(hj)-1, max(abs(hj-1), 1e-17), '-o', 'LineWidth', 1.6); hold on;
semilogy(0:numel(hn)-1, max(abs(hn-1), 1e-17), '--s', 'LineWidth', 1.6);
grid on; xlabel('Iteracja k'); ylabel('Blad bezwzgledny |z_k - 1|');
title('Szybkosc zbieznosci: Jarratt vs Newton (z^3 - 1)');
legend(sprintf('Jarratt (%d iter.)', it_j), sprintf('Newton (%d iter.)', it_n));

subplot(1, 2, 2);                       % prawy panel: degradacja dla m = 1, 2, 3
for m = 1:3
    cm = poly([ones(1, m), -2]);        % wielomian (z - 1)^m * (z + 2)
    [zm, it_m, hm] = jarratt_method(cm, 1.45+0.25i, 1e-14, 50, 'double', 'jarratt');
    semilogy(0:numel(hm)-1, max(abs(hm-1), 1e-17), '-o', 'LineWidth', 1.4); hold on;
    fprintf('Krotnosc m = %d: iter = %d, blad koncowy = %.2e\n', m, it_m, abs(zm - 1));
end
grid on; xlabel('Iteracja k'); ylabel('Blad bezwzgledny |z_k - 1|');
title('Degradacja zbieznosci dla (z-1)^m(z+2)');
legend('m = 1 (rzad 4)', 'm = 2 (liniowa)', 'm = 3 (liniowa)');
saveas(gcf, fullfile('wykresy', 'fig_zbieznosc_i_wielokrotne.png'));

%% KROK 4: Bledy zaokraglen — schemat Hornera vs ewaluacja naiwna na (z - 2)^6
z_os = linspace(1.92, 2.08, 400);
w_dokl = (z_os - 2).^6;                 % dokladna wartosc (z - 2)^6
c6 = wsp{6};

[wh_d, ~] = horner_eval(c6, z_os, 'double');
[wh_s, ~] = horner_eval(c6, z_os, 'single');
wn_d = ewaluacja_naiwna(c6, z_os, 'double');
wn_s = ewaluacja_naiwna(c6, z_os, 'single');

fprintf('\nEwaluacja (z-2)^6 — maks. blad bezwzgledny:\n');
fprintf('  double: Horner = %.2e | naiwna = %.2e\n', max(abs(wh_d - w_dokl)), max(abs(wn_d - w_dokl)));
fprintf('  single: Horner = %.2e | naiwna = %.2e\n', max(abs(double(wh_s) - w_dokl)), max(abs(double(wn_s) - w_dokl)));

figure('Color', 'w', 'Position', [100, 100, 950, 380]);
subplot(1, 2, 1);
plot(z_os, real(double(wh_s)), '-', z_os, real(double(wn_s)), ':', z_os, w_dokl, 'k-', 'LineWidth', 1.2);
grid on; xlabel('z'); ylabel('w(z)'); title('Szum zaokraglen dla (z-2)^6 w single');
legend('Horner (single)', 'Naiwna (single)', 'Dokladna');

subplot(1, 2, 2);
semilogy(z_os, max(abs(wh_d-w_dokl),1e-17), '-', z_os, max(abs(wn_d-w_dokl),1e-17), '--', ...
         z_os, max(abs(double(wh_s)-w_dokl),1e-17), '-');
grid on; xlabel('z'); ylabel('|w_{num}(z) - w(z)|'); title('Bledy bezwzgledne ewaluacji');
legend('Horner (double)', 'Naiwna (double)', 'Horner (single)', 'Location', 'east');
saveas(gcf, fullfile('wykresy', 'fig_horner_vs_naiwna.png'));

%% KROK 5: Wielomian Wilkinsona W_15 (test wektorowy dla startow wokol k = 1..15)
c15 = poly(1:15); r15 = (1:15).';
z0_w = r15 + 0.15 + 0.05i;              % punkty startowe blisko kazdego zera k = 1..15
[r15_d, ~] = jarratt_method(c15, z0_w, 1e-13, 150, 'double');
[r15_s, ~] = jarratt_method(c15, z0_w, 1e-6,  150, 'single');
r15_m      = roots(c15);
[~, ord]   = sort(real(r15_m));
r15_m      = r15_m(ord);

figure('Color', 'w', 'Position', [100, 100, 620, 380]);
semilogy(1:15, max(abs(double(r15_d) - r15), 1e-17), '-o', ...
         1:15, max(abs(double(r15_s) - r15), 1e-17), '--s', ...
         1:15, max(abs(r15_m - r15),         1e-17), ':d', 'LineWidth', 1.4);
grid on; xlabel('Numer pierwiastka k'); ylabel('Blad bezwzgledny |z_k - k|');
title('Wielomian Wilkinsona W_{15}: wplyw zlego uwarunkowania');
legend('Jarratt (double)', 'Jarratt (single)', 'MATLAB roots()', 'Location', 'northwest');
saveas(gcf, fullfile('wykresy', 'fig_wilkinson.png'));

%% KROK 6: Fraktale Newtona-Jarratta dla z^3 - 1 (Jarratt vs Newton)
[~, ~, sr_j] = jarratt_fractal([1,0,0,-1], [-2,2], 300, 1e-10, 40, 'double', 'jarratt');
saveas(gcf, fullfile('wykresy', 'fig_fraktal_jarratt.png'));
[~, ~, sr_n] = jarratt_fractal([1,0,0,-1], [-2,2], 300, 1e-10, 40, 'double', 'newton');
saveas(gcf, fullfile('wykresy', 'fig_fraktal_newton.png'));
fprintf('\nFraktal z^3 - 1: Jarratt sr. %.2f iter. vs Newton sr. %.2f iter.\n', sr_j, sr_n);

%% FUNKCJA POMOCNICZA: naiwna ewaluacja sum(a_k * z^k) do porownania z Hornerem
function w = ewaluacja_naiwna(c, z, prec)
    c = cast(c, prec); z = cast(z, prec); n = numel(c) - 1;
    w = zeros(size(z), prec);
    for k = 1:(n+1)
        w = w + c(k) .* (z .^ (n - k + 1));
    end
end
