function [all_roots, iters_per_root] = jarratt_all_roots(coeffs, tol, max_iter, precision)
% JARRATT_ALL_ROOTS Wyznacza wszystkie zera wielomianu metoda Jarratta z deflacja.
%
%   [all_roots, iters_per_root] = JARRATT_ALL_ROOTS(coeffs, tol, max_iter, precision)
%   znajduje wszystkie n pierwiastkow wielomianu stopnia n, laczac start
%   wielopunktowy wokol srodka ciezkosci zer, deflacje syntetyczna Hornera
%   oraz krotkie polerowanie na oryginalnym wielomianie.
%
%   Wejscie:
%       coeffs    - wektor wspolczynnikow wielomianu [a_n, ..., a_0]
%       tol       - (opcjonalnie) tolerancja zbieznosci
%       max_iter  - (opcjonalnie) limit iteracji (domyslnie 100)
%       precision - (opcjonalnie) 'double' (complex128) lub 'single' (complex64)
%
%   Wyjscie:
%       all_roots      - wektor kolumnowy wyznaczonych pierwiastkow
%       iters_per_root - liczba iteracji dla kazdego pierwiastka
%
%   Przyklad wywolania:
%       [r, it]   = jarratt_all_roots([1, -1, -3, 5, -2], 1e-12, 100, 'double');
%       [r_s, ~]  = jarratt_all_roots([1, 0, 0, -1], 1e-5, 100, 'single');
%       [r_w, ~]  = jarratt_all_roots(poly(1:15), 1e-13, 150, 'double');

    if nargin < 4 || isempty(precision), precision = 'double'; end
    is_single = strcmpi(precision, 'single') || strcmpi(precision, 'complex64');
    cls = 'double';
    if is_single, cls = 'single'; end
    if nargin < 2 || isempty(tol)
        if is_single, tol = 1e-5; else, tol = 1e-12; end
    end
    if nargin < 3 || isempty(max_iter), max_iter = 100; end

    % Usuniecie wiodacych zer i rzutowanie wspolczynnikow
    c = coeffs(find(coeffs ~= 0, 1, 'first'):end);
    p_orig = complex(cast(real(c(:).'), cls), cast(imag(c(:).'), cls));
    p_curr = p_orig;
    deg = numel(p_orig) - 1;

    all_roots = complex(zeros(deg, 1, cls));
    iters_per_root = zeros(deg, 1, 'int32');
    k_out = 0;

    % Wyodrebnienie ewentualnych zer w z = 0 (np. gdy a_0 = 0)
    while numel(p_curr) > 1 && p_curr(end) == 0
        k_out = k_out + 1;
        all_roots(k_out) = 0;
        p_curr = p_curr(1:end-1);
    end

    % Kolejne szukanie pierwiastkow i deflacja Hornera
    while numel(p_curr) > 2
        k_out = k_out + 1;
        m = numel(p_curr) - 1;

        % Punkty startowe na dwoch okregach wokol centroidu zer (-a_{n-1}/(n*a_n))
        zc = -double(p_curr(2)) / (m * double(p_curr(1)));
        R = max(0.5, (abs(double(p_curr(end)) / double(p_curr(1))))^(1/m));
        R = min(R, 0.2 * (double(realmax(cls))^(1/m)));
        th1 = linspace(0, 2*pi, 13) + 0.13; th1(end) = [];
        th2 = linspace(0, 2*pi, 13) + 0.71; th2(end) = [];
        z_starts = zc + [0.45 * R * exp(1i * th1), 1.25 * R * exp(1i * th2)];

        [cands, c_it, c_ok] = jarratt_method(p_curr, z_starts, tol, max_iter, cls);
        [w_cand, ~] = horner_eval(p_curr, cands, cls);
        res = abs(w_cand);

        % Wybor najlepszego kandydata (preferujemy male rezyduum i mniejsze |z|)
        good = find(c_ok & isfinite(res));
        if ~isempty(good)
            close_best = good(res(good) <= max(cast(100, cls) * min(res(good)), cast(tol, cls)));
            [~, pos] = min(abs(cands(close_best)));
            best = close_best(pos);
        else
            [~, best] = min(res);
        end

        r_raw = cands(best);
        it_raw = c_it(best);

        % Polerowanie znalezionego zera na oryginalnym wielomianie
        r_final = r_raw;
        [r_pol, it_pol, ok_pol] = jarratt_method(p_orig, r_raw, tol, 15, cls);
        [w_old, ~] = horner_eval(p_orig, r_raw, cls);
        [w_new, ~] = horner_eval(p_orig, r_pol, cls);
        if ok_pol && abs(r_pol - r_raw) <= cast(1e-2, cls) * max(cast(1, cls), abs(r_raw)) && abs(w_new) <= abs(w_old)
            r_final = r_pol;
            it_raw = it_raw + it_pol;
        end

        all_roots(k_out) = r_final;
        iters_per_root(k_out) = it_raw;

        % Deflacja syntetyczna Hornera: p_curr(z) / (z - r_raw)
        q = complex(zeros(1, m, cls));
        q(1) = p_curr(1);
        for j = 2:m
            q(j) = q(j-1) * r_raw + p_curr(j);
        end
        p_curr = q;
    end

    % Ostatni pierwiastek z rownania liniowego a*z + b = 0
    if numel(p_curr) == 2
        k_out = k_out + 1;
        all_roots(k_out) = -p_curr(2) / p_curr(1);
        iters_per_root(k_out) = 1;
    end
end
