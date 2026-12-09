function [roots_out, iters, converged, info] = jarratt_method(coeffs, z0, tol, max_iter, precision, method_type)
% JARRATT_METHOD Wyznaczanie zer wielomianu w C metoda Jarratta (4. rzedu).
%
%   [roots_out, iters, converged, info] = JARRATT_METHOD(coeffs, z0, tol, max_iter, precision, method_type)
%   wyznacza zera wielomianu o wspolczynnikach coeffs startujac z punktow z0
%   (skalar, wektor lub macierz 2D) za pomoca dwukrokowej metody Jarratta
%   czwartego rzedu:
%       y_k     = z_k - (2/3) * w(z_k) / w'(z_k),
%       z_{k+1} = z_k - (1/2) * (3*w'(y_k) + w'(z_k)) / (3*w'(y_k) - w'(z_k))
%                             * w(z_k) / w'(z_k).
%   Implementacja jest w pelni zwektoryzowana po tablicy z0 i wykorzystuje
%   uogolniony schemat Hornera bez obliczen symbolicznych.
%
%   Wejscie:
%       coeffs      - wektor wspolczynnikow wielomianu [a_n, a_{n-1}, ..., a_0].
%       z0          - punkt startowy lub tablica punktow startowych w C.
%       tol         - (opcjonalnie) tolerancja zbieznosci (domyslnie 1e-12 dla
%                     'double' oraz 1e-5 dla 'single').
%       max_iter    - (opcjonalnie) maksymalna liczba iteracji (domyslnie 100).
%       precision   - (opcjonalnie) precyzja arytmetyki: 'double'/'complex128'
%                     (domyslnie) lub 'single'/'complex64'.
%       method_type - (opcjonalnie) 'jarratt' (domyslnie) lub 'newton' (do
%                     bezposredniego porownania rzedu i obszarow zbieznosci).
%
%   Wyjscie:
%       roots_out   - wyznaczone przyblizenia zer (rozmiar jak z0).
%       iters       - liczba wykonanych iteracji dla kazdego punktu z0.
%       converged   - tablica logiczna (true jesli spelniono kryterium stopu).
%       info        - struktura diagnostyczna zawierajaca m.in.:
%                     .residuals - wartosci |w(roots_out)|,
%                     .status    - kod statusu (1: zbiezny, 0: limit iteracji,
%                                  -1: osobliwosc pochodnej/mianownika, -2: rozbieznosc),
%                     .history   - wektor kolejnych przyblizen z_k (wypelniany
%                                  gdy z0 jest skalarem),
%                     .precision - uzyta precyzja ('double' lub 'single'),
%                     .method    - uzyta metoda ('jarratt' lub 'newton').
%
%   Przyklad:
%       [r, k, ok, info] = jarratt_method([1, 0, 0, -1], 0.5 + 0.5i, 1e-12, 50, 'double');
%
%   Zobacz tez: HORNER_EVAL, JARRATT_ALL_ROOTS, JARRATT_FRACTAL, COMPUTE_ERROR_METRICS.

    if nargin < 5 || isempty(precision)
        precision = 'double';
    end
    if nargin < 6 || isempty(method_type)
        method_type = 'jarratt';
    end

    p_str = lower(strtrim(char(precision)));
    if any(strcmp(p_str, {'single', 'complex64'}))
        cls = 'single';
    elseif any(strcmp(p_str, {'double', 'complex128'}))
        cls = 'double';
    else
        error('jarratt_method:InvalidPrecision', 'Nieznana precyzja: %s', p_str);
    end

    if nargin < 3 || isempty(tol)
        if strcmp(cls, 'single')
            tol = 1e-5;
        else
            tol = 1e-12;
        end
    end
    if nargin < 4 || isempty(max_iter)
        max_iter = 100;
    end

    m_str = lower(strtrim(char(method_type)));
    if ~any(strcmp(m_str, {'jarratt', 'newton'}))
        error('jarratt_method:InvalidMethod', 'Dozwolone metody to ''jarratt'' lub ''newton''.');
    end

    % Usuniecie wiodacych zer z wektora wspolczynnikow
    coeffs = coeffs(:).';
    first_nz = find(coeffs ~= 0, 1, 'first');
    if isempty(first_nz)
        error('jarratt_method:ZeroPolynomial', 'Wielomian jest tozsamosciowo zerowy.');
    end
    coeffs = coeffs(first_nz:end);

    % Rzutowanie do zadanej precyzji (complex64 lub complex128)
    if strcmp(cls, 'single')
        c = complex(single(real(coeffs)), single(imag(coeffs)));
        z = complex(single(real(z0)), single(imag(z0)));
        tol_c = single(tol);
        eps_guard = single(1e-30);
        div_limit = single(1e15);
    else
        c = complex(double(real(coeffs)), double(imag(coeffs)));
        z = complex(double(real(z0)), double(imag(z0)));
        tol_c = double(tol);
        eps_guard = double(1e-300);
        div_limit = double(1e100);
    end

    two_thirds = cast(2 / 3, cls);
    half_val = cast(0.5, cls);
    three_val = cast(3, cls);
    one_val = cast(1, cls);

    sz = size(z);
    iters = zeros(sz, 'int32');
    converged = false(sz);
    status = zeros(sz, 'int8');
    active = true(sz);

    % Zapis historii iteracji dla pojedynczego punktu startowego (do analizy EOC)
    track_history = isscalar(z);
    if track_history
        history = complex(zeros(1, max_iter + 1, cls), zeros(1, max_iter + 1, cls));
        history(1) = z;
        hist_len = 1;
    else
        history = [];
    end

    % Sprawdzenie warunku poczatkowego (tylko gdy z0 jest dokladnym zerem w(z0)==0,
    % aby nie przerywac przedwczesnie na plaskich pierwiastkach wielokrotnych/klastrach)
    [w0, ~] = horner_eval(c, z, cls);
    already_root = (w0 == 0);
    if any(already_root(:))
        converged(already_root) = true;
        status(already_root) = int8(1);
        active(already_root) = false;
    end

    % Glowna petla iteracyjna (zwektoryzowana po aktywnych punktach)
    for k = 1:max_iter
        if ~any(active(:))
            break;
        end

        za = z(active);
        [wa, dwa] = horner_eval(c, za, cls);

        % Wykrycie osobliwosci pochodnej w'(z_k) ~= 0
        bad_dw = (abs(dwa) < eps_guard) | ~isfinite(wa) | ~isfinite(dwa);

        if strcmp(m_str, 'newton')
            step = wa ./ dwa;
            bad_step = bad_dw | ~isfinite(step);
        else
            % Krok predykcyjny Jarratta: y_k = z_k - (2/3) * w(z_k) / w'(z_k)
            u = wa ./ dwa;
            ya = za - two_thirds * u;

            % Ewaluacja pochodnej w punkcie posrednim y_k (schemat Hornera)
            [~, dwya] = horner_eval(c, ya, cls);

            % Krok korekcyjny Jarratta (4. rzedu)
            denom = three_val * dwya - dwa;
            numer = three_val * dwya + dwa;
            bad_denom = (abs(denom) < eps_guard) | ~isfinite(dwya);

            step = half_val * (numer ./ denom) .* u;
            bad_step = bad_dw | bad_denom | ~isfinite(step);
        end

        z_new = za - step;

        % Ochrona przed rozbieznoscia do nieskonczonosci
        diverged = ~bad_step & (abs(z_new) > div_limit | ~isfinite(z_new));

        % Kryterium stopu: maly krok wzgledny ORAZ male rezyduum (lub bardzo maly krok
        % przy stagnacji dla pierwiastkow wielokrotnych / zlej precyzji)
        scale = max(one_val, abs(z_new));
        step_small = ~bad_step & ~diverged & (abs(step) <= tol_c * scale);

        % Ewaluacja rezyduum tylko dla kandydatow spelniajacych warunek kroku
        conv_local = false(size(za));
        if any(step_small)
            [w_check, ~] = horner_eval(c, z_new(step_small), cls);
            % Zbieznosc gdy |w(z)| <= tol lub krok ponizej 10*eps (granica maszynowa)
            res_ok = (abs(w_check) <= tol_c) | (abs(step(step_small)) <= cast(10, cls) * cast(eps(cls), cls) * scale(step_small));
            idx_small = find(step_small);
            conv_local(idx_small(res_ok)) = true;
        end

        % Aktualizacja tablic wynikowych za pomoca indeksow aktywnych
        active_idx = find(active);

        % Punkty prawidlowe (nie-osobliwe)
        valid_local = ~bad_step;
        z(active_idx(valid_local)) = z_new(valid_local);
        iters(active_idx) = int32(k);

        % Oznaczenie zbieznych
        if any(conv_local)
            conv_idx = active_idx(conv_local);
            converged(conv_idx) = true;
            status(conv_idx) = int8(1);
            active(conv_idx) = false;
        end

        % Oznaczenie osobliwosci
        if any(bad_step)
            bad_idx = active_idx(bad_step);
            status(bad_idx) = int8(-1);
            active(bad_idx) = false;
        end

        % Oznaczenie rozbieznych
        if any(diverged)
            div_idx = active_idx(diverged);
            status(div_idx) = int8(-2);
            active(div_idx) = false;
        end

        if track_history
            hist_len = hist_len + 1;
            history(hist_len) = z;
        end
    end

    roots_out = z;

    % Obliczenie koncowych rezyduow
    [w_final, ~] = horner_eval(c, roots_out, cls);
    info = struct();
    info.residuals = abs(w_final);
    info.status = status;
    info.precision = cls;
    info.method = m_str;
    if track_history
        info.history = history(1:hist_len);
    else
        info.history = [];
    end
end
