function [zera, iters_out] = jarratt_all_roots(coeffs, tol, max_iter, prec)
% JARRATT_ALL_ROOTS Wyznacza wszystkie n pierwiastkow wielomianu metoda Jarratta.
%
%   Algorytm szuka kolejno po jednym zerze (startujac z 24 punktow na okregach),
%   doprecyzowuje je na oryginalnym wielomianie (polerowanie), a nastepnie
%   obniza stopien wielomianu deflacja Hornera (dzielenie przez z - r).
%
%   Wejscie:
%       coeffs    - wspolczynniki wielomianu [a_n, ..., a_0]
%       tol       - tolerancja zbieznosci (domyslnie 1e-12 / 1e-5)
%       max_iter  - limit iteracji na pierwiastek (domyslnie 100)
%       prec      - 'double' (complex128) lub 'single' (complex64)
%
%   Wyjscie:
%       zera      - wektor wszystkich n wyznaczonych pierwiastkow
%       iters_out - liczba iteracji dla kazdego pierwiastka
%
%   Przyklad wywolania:
%       [r, it] = jarratt_all_roots([1, -1, -3, 5, -2], 1e-12, 100, 'double');
%       [r, it] = jarratt_all_roots(poly(1:15), 1e-13, 150, 'double');

    % Krok 1: Wartosci domyslne i rzutowanie wspolczynnikow do prec
    if nargin < 4 || isempty(prec), prec = 'double'; end
    if strcmpi(prec, 'complex64'),  prec = 'single'; end
    if strcmpi(prec, 'complex128'), prec = 'double'; end
    if nargin < 2 || isempty(tol)
        if strcmpi(prec, 'single'), tol = 1e-5; else, tol = 1e-12; end
    end
    if nargin < 3 || isempty(max_iter), max_iter = 100; end

    p_orig = complex(cast(real(coeffs), prec), cast(imag(coeffs), prec));
    p = p_orig;                     % biezacy wielomian (bedzie dzielony)
    n = numel(p) - 1;               % stopien wielomianu = liczba pierwiastkow

    zera      = complex(zeros(n, 1, prec));
    iters_out = zeros(n, 1);

    % Krok 2: Wyznaczamy kolejne n pierwiastkow
    for k = 1:n
        m = numel(p) - 1;           % stopien aktualnego wielomianu p

        if p(end) == 0              % przypadek a_0 = 0 -> dokladne zero w z = 0
            r = 0; it = 0;
        elseif m == 1               % wielomian liniowy a*z + b = 0
            r = -p(2) / p(1); it = 1;
        else
            % Rozmieszczamy 24 punkty startowe na dwoch okregach wokol srodka zer
            srodek = -double(p(2)) / (m * double(p(1)));
            R = max(0.5, abs(double(p(end)) / double(p(1)))^(1/m));
            R = min(R, 0.2 * double(realmax(prec))^(1/m)); % ochrona przed Inf w single
            katy = linspace(0, 2*pi, 13); katy(end) = [];
            starty = srodek + [0.45*R*exp(1i*(katy+0.13)), 1.25*R*exp(1i*(katy+0.71))];

            % Szukamy zera naraz z 24 punktow startowych i wybieramy najlepszy
            [kand, it_k] = jarratt_method(p, starty, tol, max_iter, prec);
            [res, ~] = horner_eval(p, kand, prec);
            res = abs(res);
            % Sposrod najlepszych rezyduow bierzemy mniejsze |z| (stabilna deflacja)
            dobre = find(isfinite(res) & res <= max(100 * min(res), tol));
            if isempty(dobre), [~, best] = min(res);
            else, [~, pos] = min(abs(kand(dobre))); best = dobre(pos);
            end
            r = kand(best); it = it_k(best);
        end

        % Krok 3: Krotkie polerowanie na oryginalnym wielomianie (usuwa blad deflacji)
        [r_pol, it_p] = jarratt_method(p_orig, r, tol, 15, prec);
        [w1, ~] = horner_eval(p_orig, r, prec);
        [w2, ~] = horner_eval(p_orig, r_pol, prec);
        if abs(r_pol - r) <= 1e-2 * max(1, abs(r)) && abs(w2) <= abs(w1)
            zera(k) = r_pol; iters_out(k) = it + it_p;
        else
            zera(k) = r;     iters_out(k) = it;
        end

        % Krok 4: Deflacja Hornera — dzielimy wielomian p(z) przez (z - r)
        if m > 1
            q = complex(zeros(1, m, prec));
            q(1) = p(1);
            for j = 2:m
                q(j) = q(j-1) * r + p(j);
            end
            p = q;
        end
    end
end
