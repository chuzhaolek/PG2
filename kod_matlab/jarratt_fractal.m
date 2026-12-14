function [root_idx, iters, sr_iter] = jarratt_fractal(coeffs, lim, N, tol, max_iter, prec, metoda)
% JARRATT_FRACTAL Rysuje fraktale Newtona-Jarratta (obszary i szybkosc zbieznosci).
%
%   Wejscie:
%       coeffs   - wspolczynniki wielomianu [a_n, ..., a_0]
%       lim      - zakres wykresu [min, max] dla obu osi (domyslnie [-2, 2])
%       N        - rozdzielczosc siatki N x N (domyslnie 300)
%       tol      - tolerancja stopu (domyslnie 1e-8)
%       max_iter - maksymalna liczba iteracji (domyslnie 40)
%       prec     - 'double' (domyslnie) lub 'single'
%       metoda   - 'jarratt' (domyslnie) lub 'newton'
%
%   Wyjscie:
%       root_idx - macierz numerow pierwiastkow dla kazdego punktu siatki
%       iters    - macierz liczby iteracji dla kazdego punktu
%       sr_iter  - srednia liczba iteracji na calej siatce
%
%   Przyklad wywolania:
%       [idx, it, sr] = jarratt_fractal([1, 0, 0, -1], [-2, 2], 300, 1e-10, 40, 'double', 'jarratt');
%       jarratt_fractal([1, 0, 0, -1], [-2, 2], 300, 1e-10, 40, 'double', 'newton');

    % Krok 1: Wartosci domyslne
    if nargin < 2 || isempty(lim),      lim = [-2, 2];      end
    if nargin < 3 || isempty(N),        N = 300;            end
    if nargin < 4 || isempty(tol),      tol = 1e-8;         end
    if nargin < 5 || isempty(max_iter), max_iter = 40;      end
    if nargin < 6 || isempty(prec),     prec = 'double';    end
    if strcmpi(prec, 'complex64'),      prec = 'single';    end
    if strcmpi(prec, 'complex128'),     prec = 'double';    end
    if nargin < 7 || isempty(metoda),   metoda = 'jarratt'; end

    % Krok 2: Tworzymy siatke N x N punktow startowych na plaszczyznie zespolonej
    os = linspace(lim(1), lim(2), N);
    [X, Y] = meshgrid(os, os);
    Z0 = X + 1i * Y;

    % Krok 3: Uruchamiamy metode iteracyjna naraz na calej siatce (wektorowo!)
    [Z_kon, iters] = jarratt_method(coeffs, Z0, tol, max_iter, prec, metoda);
    sr_iter = mean(iters(:));

    % Krok 4: Dopasowujemy kazdy punkt siatki do najblizszego pierwiastka
    zera_ref = roots(double(coeffs));
    root_idx = zeros(N, N);
    min_odl  = inf(N, N);
    for r = 1:numel(zera_ref)
        odl = abs(double(Z_kon) - zera_ref(r));
        lepszy = (odl < min_odl) & (odl < 0.1);
        root_idx(lepszy) = r;
        min_odl(lepszy)  = odl(lepszy);
    end

    % Krok 5: Rysujemy 2 wykresy obok siebie: baseny zbieznosci i liczbe iteracji
    figure('Color', 'w', 'Position', [100, 100, 950, 400]);

    subplot(1, 2, 1);                       % lewy wykres: kolor = do ktorego zera zbiega
    imagesc(os, os, root_idx); set(gca, 'YDir', 'normal'); hold on;
    plot(real(zera_ref), imag(zera_ref), 'wo', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
    axis equal; xlim(lim); ylim(lim);
    xlabel('Re(z)'); ylabel('Im(z)');
    title(sprintf('Obszary zbieznosci (%s, %s)', upper(metoda), prec));

    subplot(1, 2, 2);                       % prawy wykres: kolor = ile iteracji zajelo
    imagesc(os, os, iters); set(gca, 'YDir', 'normal');
    cb = colorbar; cb.Label.String = 'Liczba iteracji';
    axis equal; xlim(lim); ylim(lim);
    xlabel('Re(z)'); ylabel('Im(z)');
    title(sprintf('Szybkosc zbieznosci (sr. %.2f iter.)', sr_iter));
end
