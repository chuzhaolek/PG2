function [fractal_data, fig_handle] = jarratt_fractal(coeffs, x_lim, y_lim, grid_res, tol, max_iter, precision, method_type, make_plot)
% JARRATT_FRACTAL Generuje i wizualizuje fraktale Newtona-Jarratta na plaszczyznie C.
%
%   [fractal_data, fig_handle] = JARRATT_FRACTAL(coeffs, x_lim, y_lim, grid_res, ...
%       tol, max_iter, precision, method_type, make_plot)
%   uruchamia zwektoryzowana metode Jarratta (lub Newtona) na regularnej siatce
%   punktow zespolonych w prostokacie [x_lim(1), x_lim(2)] x [y_lim(1), y_lim(2)],
%   klasyfikuje kazdy punkt do odpowiedniego obszaru przyciagania (basenu
%   zbieznosci) pierwiastka oraz rejestruje liczbe iteracji potrzebna do
%   osiagniecia zadanej tolerancji.
%
%   Wejscie:
%       coeffs      - wektor wspolczynnikow wielomianu [a_n, ..., a_0].
%       x_lim       - zakres osi rzeczywistej [xmin, xmax] (domyslnie [-2, 2]).
%       y_lim       - zakres osi urojonej [ymin, ymax] (domyslnie [-2, 2]).
%       grid_res    - rozdzielczosc siatki (liczba punktow na os, domyslnie 400).
%       tol         - tolerancja zbieznosci (domyslnie 1e-10 dla double, 1e-4 dla single).
%       max_iter    - limit iteracji (domyslnie 40).
%       precision   - 'double'/'complex128' (domyslnie) lub 'single'/'complex64'.
%       method_type - 'jarratt' (domyslnie) lub 'newton'.
%       make_plot   - czy narysowac figure z basenami i mapa iteracji (domyslnie true).
%
%   Wyjscie:
%       fractal_data - struktura wynikowa:
%                      .x, .y        - wektory wspolrzednych siatki,
%                      .root_idx     - macierz indeksow pierwiastkow (0 = brak zbieznosci),
%                      .iters        - macierz liczby iteracji,
%                      .converged    - macierz logiczna zbieznosci,
%                      .unique_roots - unikalne pierwiastki referencyjne,
%                      .conv_rate    - procent zbieznych punktow siatki,
%                      .mean_iters   - srednia liczba iteracji (dla zbieznych),
%                      .elapsed_sec  - czas obliczen w sekundach.
%       fig_handle   - uchwyt do wygenerowanego wykresu (lub [] gdy make_plot=false).
%
%   Przyklad:
%       [fd, h] = jarratt_fractal([1, 0, 0, -1], [-2, 2], [-2, 2], 400, 1e-10, 40, 'double', 'jarratt', true);
%
%   Zobacz tez: JARRATT_METHOD, HORNER_EVAL, TEST_JARRATT.

    if nargin < 2 || isempty(x_lim), x_lim = [-2, 2]; end
    if nargin < 3 || isempty(y_lim), y_lim = [-2, 2]; end
    if nargin < 4 || isempty(grid_res), grid_res = 400; end
    if nargin < 7 || isempty(precision), precision = 'double'; end
    if nargin < 8 || isempty(method_type), method_type = 'jarratt'; end
    if nargin < 9 || isempty(make_plot), make_plot = true; end

    p_str = lower(strtrim(char(precision)));
    is_single = any(strcmp(p_str, {'single', 'complex64'}));
    if nargin < 5 || isempty(tol)
        if is_single
            tol = 1e-4;
        else
            tol = 1e-10;
        end
    end
    if nargin < 6 || isempty(max_iter), max_iter = 40; end

    % Budowa siatki punktow startowych na plaszczyznie zespolonej
    x = linspace(x_lim(1), x_lim(2), grid_res);
    y = linspace(y_lim(1), y_lim(2), grid_res);
    [X, Y] = meshgrid(x, y);
    Z0 = X + 1i * Y;

    % Wywolanie zwektoryzowanej metody iteracyjnej na calej siatce naraz
    t_start = tic;
    [Z_end, iters, converged, ~] = jarratt_method(coeffs, Z0, tol, max_iter, precision, method_type);
    elapsed_sec = toc(t_start);

    % Wyznaczenie unikalnych pierwiastkow referencyjnych (z wbudowanej funkcji roots)
    ref_all = roots(double(coeffs(:).'));
    unique_roots = cluster_unique_roots(ref_all, 1e-3);
    n_roots = numel(unique_roots);

    % Przypisanie kazdego zbieznego punktu do najblizszego pierwiastka (zwektoryzowane)
    root_idx = zeros(size(Z0), 'int32');
    Z_end_dbl = double(Z_end);
    min_dist = inf(size(Z0));
    assign_tol = max(1e-2, 100 * double(tol));

    for r = 1:n_roots
        d = abs(Z_end_dbl - unique_roots(r));
        better = converged & (d < min_dist) & (d <= assign_tol);
        root_idx(better) = int32(r);
        min_dist(better) = d(better);
    end

    conv_rate = 100 * mean(converged(:));
    if any(converged(:))
        mean_iters = mean(double(iters(converged)));
    else
        mean_iters = NaN;
    end

    fractal_data = struct();
    fractal_data.x = x;
    fractal_data.y = y;
    fractal_data.root_idx = root_idx;
    fractal_data.iters = iters;
    fractal_data.converged = converged;
    fractal_data.unique_roots = unique_roots;
    fractal_data.conv_rate = conv_rate;
    fractal_data.mean_iters = mean_iters;
    fractal_data.elapsed_sec = elapsed_sec;
    fractal_data.precision = precision;
    fractal_data.method_type = method_type;

    fig_handle = [];
    if make_plot
        fig_handle = plot_fractal_figure(fractal_data, max_iter);
    end
end

function u_roots = cluster_unique_roots(r_vec, merge_tol)
% CLUSTER_UNIQUE_ROOTS Grupuje pierwiastki wielokrotne w unikalne reprezentanty.
    u_roots = [];
    for k = 1:numel(r_vec)
        rk = r_vec(k);
        if isempty(u_roots) || all(abs(u_roots - rk) > merge_tol)
            u_roots(end + 1, 1) = rk; %#ok<AGROW>
        end
    end
    % Sortowanie po kacie fazowym i czesci rzeczywistej dla powtarzalnosci kolorow
    [~, ord] = sortrows([round(real(u_roots), 3), round(imag(u_roots), 3)]);
    u_roots = u_roots(ord);
end

function h_fig = plot_fractal_figure(fd, max_iter)
% PLOT_FRACTAL_FIGURE Tworzy wizualizacje basenow przyciagania i szybkosci zbieznosci.
    h_fig = figure('Color', 'w', 'Position', [100, 100, 1100, 480]);

    % Paleta barw dla basenow (cieniowana liczba iteracji)
    n_roots = max(1, numel(fd.unique_roots));
    base_colors = lines(max(n_roots, 7));
    [rows, cols] = size(fd.root_idx);
    rgb = zeros(rows, cols, 3);

    % Cieniowanie: szybsza zbieznosc = jasniejszy kolor, wolniejsza = ciemniejszy
    shade = 1 - 0.65 * min(double(fd.iters) / max(1, double(max_iter)), 1);
    for r = 1:n_roots
        mask = (fd.root_idx == r);
        for ch = 1:3
            layer = rgb(:, :, ch);
            layer(mask) = base_colors(r, ch) * shade(mask);
            rgb(:, :, ch) = layer;
        end
    end
    % Punkty niezbiezne pozostaja czarne (0, 0, 0)

    % Panel 1: Obszary zbieznosci (fraktal)
    subplot(1, 2, 1);
    image(fd.x, fd.y, rgb);
    set(gca, 'YDir', 'normal');
    hold on;
    plot(real(fd.unique_roots), imag(fd.unique_roots), 'wo', ...
        'MarkerFaceColor', 'k', 'MarkerSize', 6, 'LineWidth', 1.2);
    hold off;
    axis equal;
    xlim([fd.x(1), fd.x(end)]);
    ylim([fd.y(1), fd.y(end)]);
    xlabel('Re(z)');
    ylabel('Im(z)');
    title(sprintf('Obszary zbieznosci (%s, %s)\nZbieznosc: %.2f%%, sr. iter.: %.2f', ...
        upper(fd.method_type), fd.precision, fd.conv_rate, fd.mean_iters));

    % Panel 2: Mapa szybkosci zbieznosci (liczba iteracji)
    subplot(1, 2, 2);
    imagesc(fd.x, fd.y, double(fd.iters));
    set(gca, 'YDir', 'normal');
    if exist('turbo', 'file')
        colormap(gca, 'turbo');
    else
        colormap(gca, 'parula');
    end
    cb = colorbar;
    cb.Label.String = 'Liczba iteracji';
    caxis([0, max_iter]);
    hold on;
    plot(real(fd.unique_roots), imag(fd.unique_roots), 'wo', ...
        'MarkerFaceColor', 'k', 'MarkerSize', 5, 'LineWidth', 1.1);
    hold off;
    axis equal;
    xlim([fd.x(1), fd.x(end)]);
    ylim([fd.y(1), fd.y(end)]);
    xlabel('Re(z)');
    ylabel('Im(z)');
    title(sprintf('Szybkosc zbieznosci (%s, %s)', upper(fd.method_type), fd.precision));
end
