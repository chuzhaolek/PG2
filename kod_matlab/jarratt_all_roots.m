function [all_roots, details] = jarratt_all_roots(coeffs, tol, max_iter, precision, n_starts, do_polish)
% JARRATT_ALL_ROOTS Wyznacza wszystkie zera wielomianu w C metoda Jarratta.
%
%   [all_roots, details] = JARRATT_ALL_ROOTS(coeffs, tol, max_iter, precision, n_starts, do_polish)
%   znajduje wszystkie n pierwiastkow (z uwzglednieniem krotnosci) wielomianu
%   stopnia n o wspolczynnikach coeffs, laczac zwektoryzowana metode Jarratta
%   z wielopunktowym startem na okregu Cauchy'ego-Fujiwary, stabilna deflacja
%   Hornera (z preferencja pierwiastkow o najmniejszym module wg Wilkinsona)
%   oraz opcjonalnym polerowaniem (polishing) na wielomianie pierwotnym.
%
%   Wejscie:
%       coeffs    - wektor wspolczynnikow wielomianu [a_n, a_{n-1}, ..., a_0].
%       tol       - (opcjonalnie) tolerancja zbieznosci (domyslnie 1e-12 dla
%                   'double', 1e-5 dla 'single').
%       max_iter  - (opcjonalnie) limit iteracji na jedno zero (domyslnie 100).
%       precision - (opcjonalnie) 'double'/'complex128' (domyslnie) lub
%                   'single'/'complex64'.
%       n_starts  - (opcjonalnie) liczba punktow startowych na okregu dla
%                   kazdego etapu deflacji (domyslnie 24).
%       do_polish - (opcjonalnie) czy polerowac znalezione zera na wielomianie
%                   oryginalnym (domyslnie true).
%
%   Wyjscie:
%       all_roots - wektor kolumnowy n wyznaczonych pierwiastkow zespolonych.
%       details   - struktura diagnostyczna zawierajaca:
%                   .iters_per_root - liczba iteracji dla kazdego pierwiastka,
%                   .residuals      - wartosci |w(r_j)| na wielomianie pierwotnym,
%                   .polished       - wektor logiczny (czy zaakceptowano polerowanie),
%                   .precision      - zastosowana precyzja ('double' lub 'single').
%
%   Przyklad:
%       [r, det] = jarratt_all_roots([1, -1, -3, 5, -2], 1e-12, 100, 'double');
%
%   Zobacz tez: JARRATT_METHOD, HORNER_EVAL, COMPUTE_ERROR_METRICS.

    if nargin < 4 || isempty(precision)
        precision = 'double';
    end
    p_str = lower(strtrim(char(precision)));
    if any(strcmp(p_str, {'single', 'complex64'}))
        cls = 'single';
    elseif any(strcmp(p_str, {'double', 'complex128'}))
        cls = 'double';
    else
        error('jarratt_all_roots:InvalidPrecision', 'Nieznana precyzja: %s', p_str);
    end

    if nargin < 2 || isempty(tol)
        if strcmp(cls, 'single')
            tol = 1e-5;
        else
            tol = 1e-12;
        end
    end
    if nargin < 3 || isempty(max_iter)
        max_iter = 100;
    end
    if nargin < 5 || isempty(n_starts)
        n_starts = 24;
    end
    if nargin < 6 || isempty(do_polish)
        do_polish = true;
    end

    % Usuniecie wiodacych zer
    coeffs = coeffs(:).';
    first_nz = find(coeffs ~= 0, 1, 'first');
    if isempty(first_nz)
        error('jarratt_all_roots:ZeroPolynomial', 'Wielomian jest tozsamosciowo zerowy.');
    end
    coeffs = coeffs(first_nz:end);
    deg = numel(coeffs) - 1;

    if deg == 0
        all_roots = complex(zeros(0, 1, cls), zeros(0, 1, cls));
        details = struct('iters_per_root', [], 'residuals', [], 'polished', [], 'precision', cls);
        return;
    end

    % Rzutowanie wspolczynnikow do wybranej precyzji
    if strcmp(cls, 'single')
        p_orig = complex(single(real(coeffs)), single(imag(coeffs)));
    else
        p_orig = complex(double(real(coeffs)), double(imag(coeffs)));
    end
    p_curr = p_orig;

    all_roots = complex(zeros(deg, 1, cls), zeros(deg, 1, cls));
    iters_per_root = zeros(deg, 1, 'int32');
    polished_flags = false(deg, 1);

    % Wyciagniecie ewentualnych zer w z = 0 (przypadek a_0 = 0, np. sum_{k=1}^n a_k z^k)
    idx_out = 0;
    while numel(p_curr) > 1 && p_curr(end) == 0
        idx_out = idx_out + 1;
        all_roots(idx_out) = complex(cast(0, cls), cast(0, cls));
        iters_per_root(idx_out) = int32(0);
        p_curr = p_curr(1:end-1);
    end

    % Glowna petla deflacji dla pozostalych pierwiastkow
    while numel(p_curr) > 2
        idx_out = idx_out + 1;

        % Wyznaczenie centroidu zer (-a_{n-1}/(n*a_n)) oraz promienia startowego
        % z zabezpieczeniem przed przepelnieniem arytmetyki (zwlaszcza w single)
        m_deg = numel(p_curr) - 1;
        z_centroid = -double(p_curr(2)) / (m_deg * double(p_curr(1)));
        r_geo = (abs(double(p_curr(end)) / double(p_curr(1)))) ^ (1 / m_deg);
        if ~isfinite(r_geo) || r_geo <= 1e-6
            r_geo = 1.0;
        end
        r_safe = (double(realmax(cls)) ^ (1 / max(m_deg, 1))) * 0.2;
        R_use = min(max(r_geo, 0.5), r_safe);

        % Dwa koncentryczne okregi startowe wokol centroidu z asymetrycznym przesunieciem fazy
        n_half = max(4, floor(n_starts / 2));
        theta1 = 2 * pi * (0:n_half-1) / n_half + 0.137;
        theta2 = 2 * pi * (0:n_starts-n_half-1) / max(1, n_starts - n_half) + 0.719;
        z_starts = z_centroid + [0.45 * R_use * exp(1i * theta1), 1.25 * R_use * exp(1i * theta2)];

        [cand_roots, cand_iters, cand_conv, cand_info] = jarratt_method(p_curr, z_starts, tol, max_iter, cls);

        % Wybor najlepszego kandydata: priorytet dla zbieznych o malym rezyduum
        % oraz mniejszym module (stabilnosc deflacji w przod wg Wilkinsona)
        finite_mask = isfinite(cand_roots) & isfinite(cand_info.residuals);
        good_mask = cand_conv & finite_mask;

        if any(good_mask)
            good_idx = find(good_mask);
            min_res = min(cand_info.residuals(good_idx));
            % Dopuszczamy kandydatow w poblizu najlepszego rezyduum i wybieramy o najmniejszym |z|
            close_best = good_idx(cand_info.residuals(good_idx) <= max(cast(100, cls) * min_res, cast(tol, cls)));
            [~, rel_pos] = min(abs(cand_roots(close_best)));
            best_idx = close_best(rel_pos);
        elseif any(finite_mask)
            fin_idx = find(finite_mask);
            [~, rel_pos] = min(cand_info.residuals(fin_idx));
            best_idx = fin_idx(rel_pos);
        else
            best_idx = 1;
        end

        r_raw = cand_roots(best_idx);
        it_raw = cand_iters(best_idx);

        % Opcjonalne polerowanie (polishing) na oryginalnym wielomianie
        r_final = r_raw;
        if do_polish && isfinite(r_raw)
            [w_raw, ~] = horner_eval(p_orig, r_raw, cls);
            [r_pol, it_pol, conv_pol, info_pol] = jarratt_method(p_orig, r_raw, tol, min(20, max_iter), cls);
            max_shift = cast(1e-2, cls) * max(cast(1, cls), abs(r_raw));
            if conv_pol && isfinite(r_pol) && abs(r_pol - r_raw) <= max_shift && info_pol.residuals <= abs(w_raw)
                r_final = r_pol;
                it_raw = it_raw + it_pol;
                polished_flags(idx_out) = true;
            end
        end

        all_roots(idx_out) = r_final;
        iters_per_root(idx_out) = it_raw;

        % Deflacja syntetyczna Hornera: p_curr(z) / (z - r_raw)
        % (uzywamy r_raw z p_curr dla lepszej zgodnosci czynnika liniowego)
        m_len = numel(p_curr);
        q = complex(zeros(1, m_len - 1, cls), zeros(1, m_len - 1, cls));
        q(1) = p_curr(1);
        for j = 2:(m_len - 1)
            q(j) = q(j - 1) * r_raw + p_curr(j);
        end
        p_curr = q;
    end

    % Ostatni pierwiastek (wielomian stopnia 1: a*z + b = 0)
    if numel(p_curr) == 2
        idx_out = idx_out + 1;
        r_last = -p_curr(2) / p_curr(1);
        it_last = int32(1);
        if do_polish && isfinite(r_last)
            [w_raw, ~] = horner_eval(p_orig, r_last, cls);
            [r_pol, it_pol, conv_pol, info_pol] = jarratt_method(p_orig, r_last, tol, min(20, max_iter), cls);
            max_shift = cast(1e-2, cls) * max(cast(1, cls), abs(r_last));
            if conv_pol && isfinite(r_pol) && abs(r_pol - r_last) <= max_shift && info_pol.residuals <= abs(w_raw)
                r_last = r_pol;
                it_last = it_last + it_pol;
                polished_flags(idx_out) = true;
            end
        end
        all_roots(idx_out) = r_last;
        iters_per_root(idx_out) = it_last;
    end

    % Obliczenie rezyduow na oryginalnym wielomianie
    [w_res, ~] = horner_eval(p_orig, all_roots, cls);

    details = struct();
    details.iters_per_root = iters_per_root;
    details.residuals = abs(w_res);
    details.polished = polished_flags;
    details.precision = cls;
end
