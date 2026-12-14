%% MAIN Glowny skrypt testujacy metode Jarratta w dziedzinie zespolonej.
% Uruchomienie: wpisac `main` w Command Window (w folderze z plikami .m).
% Skrypt bada 6 wielomianow (P1-P6), porownuje metode Jarratta (double i single)
% z funkcja wbudowana roots(), sprawdza bledy schematu Hornera, degradacje dla
% pierwiastkow wielokrotnych, wielomian Wilkinsona oraz rysuje fraktale.

clear; clc; close all;
if ~exist('wykresy', 'dir'), mkdir('wykresy'); end

%% KROK 1: Definiujemy 6 wielomianow testowych (wspolczynniki i dokladne zera)
r2 = [1+1i; -2+1i; -1-2i; 2-1i];                % zera wielomianu o zespolonych a_k
r4 = [1; 1.001; 1+0.001i; -2];                  % 3 bardzo bliskie zera (klaster 1e-3)

nazwy  = {'P1: z^3 - 1'; 'P2: zespolone a_k'; 'P3: (z-1)^3*(z+2)'; ...
          'P4: klaster (1e-3)'; 'P5: Wilkinson W_15'; 'P6: (z-2)^6'};
wsp    = {[1, 0, 0, -1]; poly(r2); [1, -1, -3, 5, -2]; ...
          poly(r4); poly(1:15); [1, -12, 60, -160, 240, -192, 64]};
zera_d = {[1; -0.5+1i*sqrt(3)/2; -0.5-1i*sqrt(3)/2]; r2; [1; 1; 1; -2]; ...
          r4; (1:15).'; 2*ones(6, 1)};

%% KROK 2: Porownanie 6 wielomianow (Jarratt double vs single vs MATLAB roots)
blad_abs_d = zeros(6, 1); blad_wzg_d = zeros(6, 1); rezyduum_d = zeros(6, 1);
blad_abs_s = zeros(6, 1); rezyduum_s = zeros(6, 1); blad_abs_r = zeros(6, 1);
sr_iter_d  = zeros(6, 1);

for i = 1:6
    c = wsp{i}; ze = zera_d{i};

    % Wyznaczamy zera nasza metoda (w double i single) oraz wbudowanym roots()
    [rd, itd] = jarratt_all_roots(c, 1e-13, 150, 'double');
    [rs, ~]   = jarratt_all_roots(c, 1e-6,  150, 'single');
    rm        = roots(c);

    % Liczymy 3 metryki bledow: bezwzgledny, wzgledny i rezydualny |w(z)|
    [blad_abs_d(i), blad_wzg_d(i), rezyduum_d(i)] = policz_bledy(c, rd, ze);
    [blad_abs_s(i), ~,             rezyduum_s(i)] = policz_bledy(c, rs, ze);
    [blad_abs_r(i), ~,             ~            ] = policz_bledy(c, rm, ze);
    sr_iter_d(i) = mean(itd);
end

% Wyswietlamy czytelna tabele wynikow w konsoli
T = table(nazwy, blad_abs_d, blad_wzg_d, rezyduum_d, sr_iter_d, blad_abs_s, blad_abs_r, ...
    'VariableNames', {'Wielomian','BladAbs_dbl','BladWzg_dbl','Rezyduum_dbl','SrIter','BladAbs_sgl','BladAbs_roots'});
disp('=== TABELA POROWNAWCZA (6 wielomianow) ===');
disp(T);

% Wykres 1: Slupkowe porownanie bledow double vs single vs roots()
figure('Color', 'w', 'Position', [100, 100, 900, 380]);
bar(max([blad_abs_d, blad_abs_s, blad_abs_r], 1e-17));
set(gca, 'YScale', 'log', 'XTickLabel', {'P1','P2','P3','P4','P5','P6'});
grid on; xlabel('Przypadek testowy'); ylabel('Maks. blad bezwzgledny |z - z^*|');
title('Porownanie dokladnosci: Jarratt (double/single) vs MATLAB roots()');
legend('Jarratt double (complex128)', 'Jarratt single (complex64)', 'MATLAB roots()', 'Location', 'northwest');
saveas(gcf, fullfile('wykresy', 'fig_porownanie_precyzji.png'));

%% KROK 3: Empiryczny rzad zbieznosci (Jarratt vs Newton) i pierwiastki wielokrotne
[~, ~, hj] = jarratt_method([1,0,0,-1], 1.6+0.9i, 1e-15, 30, 'double', 'jarratt');
[~, ~, hn] = jarratt_method([1,0,0,-1], 1.6+0.9i, 1e-15, 30, 'double', 'newton');
fprintf('z^3 - 1: Jarratt EOC = %.2f (%d iter) | Newton EOC = %.2f (%d iter)\n', ...
    policz_eoc(hj, 1), numel(hj)-1, policz_eoc(hn, 1), numel(hn)-1);

figure('Color', 'w', 'Position', [100, 100, 950, 380]);
subplot(1, 2, 1);                       % lewy panel: Jarratt (rzad 4) vs Newton (rzad 2)
semilogy(0:numel(hj)-1, max(abs(hj-1), 1e-17), '-o', 'LineWidth', 1.6); hold on;
semilogy(0:numel(hn)-1, max(abs(hn-1), 1e-17), '--s', 'LineWidth', 1.6);
grid on; xlabel('Iteracja k'); ylabel('Blad |z_k - 1|');
title('Zbieznosc: Jarratt vs Newton (z^3 - 1)');
legend('Jarratt (rzad 4)', 'Newton (rzad 2)');

subplot(1, 2, 2);                       % prawy panel: degradacja dla m = 1, 2, 3
for m = 1:3
    cm = poly([ones(1, m), -2]);        % wielomian (z - 1)^m * (z + 2)
    [~, ~, hm] = jarratt_method(cm, 1.45+0.25i, 1e-14, 50, 'double', 'jarratt');
    semilogy(0:numel(hm)-1, max(abs(hm-1), 1e-17), '-o', 'LineWidth', 1.4); hold on;
    fprintf('Krotnosc m = %d: EOC = %.2f, blad koncowy = %.2e\n', m, policz_eoc(hm, 1), abs(hm(end)-1));
end
grid on; xlabel('Iteracja k'); ylabel('Blad |z_k - 1|');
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

fprintf('\nEwaluacja (z-2)^6 — maks. blad:\n');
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

%% KROK 5: Wielomian Wilkinsona W_15 (zla kondycja numeryczna)
c15 = poly(1:15); r15 = (1:15).';
[r15_d, ~] = jarratt_all_roots(c15, 1e-13, 150, 'double');
[r15_s, ~] = jarratt_all_roots(c15, 1e-6,  150, 'single');
r15_m      = roots(c15);

figure('Color', 'w', 'Position', [100, 100, 600, 380]);
semilogy(1:15, abs(dopasuj(r15_d, r15) - r15), '-o', ...
         1:15, abs(dopasuj(r15_s, r15) - r15), '--s', ...
         1:15, abs(dopasuj(r15_m, r15) - r15), ':d', 'LineWidth', 1.4);
grid on; xlabel('Numer pierwiastka k'); ylabel('Blad |z_k - k|');
title('Wielomian Wilkinsona W_{15}: wplyw zlego uwarunkowania');
legend('Jarratt (double)', 'Jarratt (single)', 'MATLAB roots()', 'Location', 'northwest');
saveas(gcf, fullfile('wykresy', 'fig_wilkinson.png'));

%% KROK 6: Fraktale Newtona-Jarratta dla z^3 - 1 (Jarratt vs Newton)
[~, ~, sr_j] = jarratt_fractal([1,0,0,-1], [-2,2], 300, 1e-10, 40, 'double', 'jarratt');
saveas(gcf, fullfile('wykresy', 'fig_fraktal_jarratt.png'));
[~, ~, sr_n] = jarratt_fractal([1,0,0,-1], [-2,2], 300, 1e-10, 40, 'double', 'newton');
saveas(gcf, fullfile('wykresy', 'fig_fraktal_newton.png'));
fprintf('\nFraktal z^3 - 1: Jarratt sr. %.2f iter. vs Newton sr. %.2f iter.\n', sr_j, sr_n);

%% FUNKCJE POMOCNICZE (krotkie narzedzia do liczenia bledow w skrypcie)
function [e_abs, e_rel, e_res] = policz_bledy(c, z_obl, z_dokl)
    z_obl = dopasuj(double(z_obl), double(z_dokl));     % dopasowanie kolejnosci zer
    roznice = abs(z_obl - double(z_dokl));
    e_abs = max(roznice);                               % 1. blad bezwzgledny
    e_rel = max(roznice ./ max(abs(double(z_dokl)), 1e-15)); % 2. blad wzgledny
    [w_val, ~] = horner_eval(double(c), z_obl, 'double');
    e_res = max(abs(w_val));                            % 3. blad rezydualny
end

function wynik = dopasuj(z_obl, z_dokl)
    % Do kazdego dokladnego zera dobiera najblizsze wyznaczone zero (1-do-1)
    n = numel(z_dokl); wynik = zeros(n, 1); uzyte = false(n, 1);
    for j = 1:n
        odl = abs(z_obl - z_dokl(j)); odl(uzyte) = Inf;
        [~, idx] = min(odl);
        wynik(j) = z_obl(idx); uzyte(idx) = true;
    end
end

function p = policz_eoc(hist, z_dokl)
    % 4. metryka: empiryczny rzad zbieznosci p = log(e_{k+1}/e_k) / log(e_k/e_{k-1})
    e = abs(double(hist) - z_dokl);
    e = e(e > 1e-14);                                   % pomijamy zera maszynowe
    for k = 2:numel(e)
        if e(k) >= 0.99 * e(k-1), e = e(1:k-1); break; end % stop przed szumem
    end
    if numel(e) < 3, p = NaN; return; end
    ilorazy = log(e(3:end) ./ e(2:end-1)) ./ log(e(2:end-1) ./ e(1:end-2));
    if numel(e) > 5, p = median(ilorazy); else, p = ilorazy(end); end
end

function w = ewaluacja_naiwna(c, z, prec)
    % Naiwne liczenie sumy a_k * z^k (do porownania bledow ze schematem Hornera)
    c = cast(c, prec); z = cast(z, prec); n = numel(c) - 1;
    w = zeros(size(z), prec);
    for k = 1:(n+1), w = w + c(k) .* (z .^ (n - k + 1)); end
end
