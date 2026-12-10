function [root_idx, iters, conv_rate, mean_iters] = jarratt_fractal(coeffs, x_lim, y_lim, N, tol, max_iter, precision, method, make_plot)
% JARRATT_FRACTAL Generuje i rysuje fraktale Newtona-Jarratta na plaszczyznie C.
%
%   [root_idx, iters, conv_rate, mean_iters] = JARRATT_FRACTAL(coeffs, x_lim, y_lim, N, tol, max_iter, precision, method, make_plot)
%   uruchamia zwektoryzowana metode Jarratta (lub Newtona) na siatce N x N
%   punktow zespolonych oraz wizualizuje baseny przyciagania i liczbe iteracji.
%
%   Wejscie:
%       coeffs    - wektor wspolczynnikow wielomianu [a_n, ..., a_0]
%       x_lim     - zakres osi Re(z), np. [-2, 2]
%       y_lim     - zakres osi Im(z), np. [-2, 2]
%       N         - rozdzielczosc siatki (domyslnie 350)
%       tol       - tolerancja zbieznosci (domyslnie 1e-8 dla double, 1e-4 dla single)
%       max_iter  - maksymalna liczba iteracji (domyslnie 40)
%       precision - 'double' (domyslnie) lub 'single'
%       method    - 'jarratt' (domyslnie) lub 'newton'
%       make_plot - czy rysowac wykres (true/false, domyslnie true)
%
%   Wyjscie:
%       root_idx   - macierz indeksow pierwiastkow (0 = brak zbieznosci)
%       iters      - macierz liczby wykonanych iteracji
%       conv_rate  - procent zbieznych punktow siatki
%       mean_iters - srednia liczba iteracji dla zbieznych punktow
%
%   Przyklad wywolania:
%       [idx, it, cr, mi] = jarratt_fractal([1, 0, 0, -1], [-2, 2], [-2, 2], 350, 1e-10, 40, 'double', 'jarratt', true);
%       jarratt_fractal([1, 0, 0, -1], [-2, 2], [-2, 2], 300, 1e-5, 40, 'single', 'newton', true);

    if nargin < 2 || isempty(x_lim), x_lim = [-2, 2]; end
    if nargin < 3 || isempty(y_lim), y_lim = [-2, 2]; end
    if nargin < 4 || isempty(N), N = 350; end
    if nargin < 7 || isempty(precision), precision = 'double'; end
    if nargin < 8 || isempty(method), method = 'jarratt'; end
    if nargin < 9 || isempty(make_plot), make_plot = true; end
    if nargin < 5 || isempty(tol)
        if strcmpi(precision, 'single'), tol = 1e-4; else, tol = 1e-8; end
    end
    if nargin < 6 || isempty(max_iter), max_iter = 40; end

    % Siatka punktow startowych w C
    x = linspace(x_lim(1), x_lim(2), N);
    y = linspace(y_lim(1), y_lim(2), N);
    [X, Y] = meshgrid(x, y);
    Z0 = X + 1i * Y;

    [Z_end, iters, conv] = jarratt_method(coeffs, Z0, tol, max_iter, precision, method);

    % Unikalne pierwiastki referencyjne z funkcji wbudowanej roots()
    r_all = roots(double(coeffs));
    u_roots = r_all(1);
    for k = 2:numel(r_all)
        if all(abs(u_roots - r_all(k)) > 1e-3)
            u_roots(end+1, 1) = r_all(k); %#ok<AGROW>
        end
    end

    % Przypisanie kazdego punktu siatki do najblizszego pierwiastka
    root_idx = zeros(N, N, 'int32');
    min_d = inf(N, N);
    Z_dbl = double(Z_end);
    for r = 1:numel(u_roots)
        d = abs(Z_dbl - u_roots(r));
        mask = conv & (d < min_d) & (d < 1e-1);
        root_idx(mask) = int32(r);
        min_d(mask) = d(mask);
    end

    conv_rate = 100 * mean(conv(:));
    mean_iters = mean(double(iters(conv)));

    if make_plot
        figure('Color', 'w', 'Position', [100, 100, 1000, 420]);
        colors = lines(max(numel(u_roots), 6));
        rgb = zeros(N, N, 3);
        shade = 1 - 0.6 * min(double(iters) / max_iter, 1);
        for r = 1:numel(u_roots)
            m = (root_idx == r);
            for ch = 1:3
                layer = rgb(:, :, ch);
                layer(m) = colors(r, ch) * shade(m);
                rgb(:, :, ch) = layer;
            end
        end

        subplot(1, 2, 1);
        image(x, y, rgb); set(gca, 'YDir', 'normal'); hold on;
        plot(real(u_roots), imag(u_roots), 'wo', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
        axis equal; xlim(x_lim); ylim(y_lim);
        xlabel('Re(z)'); ylabel('Im(z)');
        title(sprintf('Obszary zbieznosci (%s, %s)', upper(method), precision));

        subplot(1, 2, 2);
        imagesc(x, y, double(iters)); set(gca, 'YDir', 'normal');
        colormap(gca, 'parula'); cb = colorbar; cb.Label.String = 'Iteracje';
        axis equal; xlim(x_lim); ylim(y_lim);
        xlabel('Re(z)'); ylabel('Im(z)');
        title(sprintf('Szybkosc zbieznosci (sr. %.2f iter.)', mean_iters));
    end
end
