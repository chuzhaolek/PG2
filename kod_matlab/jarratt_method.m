function [z_out, iters, converged, history] = jarratt_method(coeffs, z0, tol, max_iter, precision, method)
% JARRATT_METHOD Wyznaczanie zer wielomianu w C metoda Jarratta (4. rzedu).
%
%   [z_out, iters, converged, history] = JARRATT_METHOD(coeffs, z0, tol, max_iter, precision, method)
%   wyznacza zera wielomianu w(z) = 0 startujac z z0 (skalar, wektor lub macierz)
%   za pomoca dwukrokowej metody Jarratta:
%       y_k     = z_k - (2/3) * w(z_k) / w'(z_k)
%       z_{k+1} = z_k - (1/2) * (3*w'(y_k) + w'(z_k)) / (3*w'(y_k) - w'(z_k)) * w(z_k) / w'(z_k)
%
%   Wejscie:
%       coeffs    - wektor wspolczynnikow wielomianu [a_n, ..., a_0]
%       z0        - punkt startowy lub tablica punktow startowych w C
%       tol       - (opcjonalnie) tolerancja zbieznosci (domyslnie 1e-12 / 1e-5)
%       max_iter  - (opcjonalnie) maksymalna liczba iteracji (domyslnie 100)
%       precision - (opcjonalnie) 'double' (complex128) lub 'single' (complex64)
%       method    - (opcjonalnie) 'jarratt' (domyslnie) lub 'newton' (do porownan)
%
%   Wyjscie:
%       z_out     - wyznaczone przyblizenia zer (rozmiar jak z0)
%       iters     - liczba iteracji dla kazdego punktu
%       converged - macierz logiczna zbieznosci (true/false)
%       history   - historia kolejnych przyblizen z_k (dla skalarnego z0)
%
%   Przyklad wywolania:
%       [r, it, ok, hist] = jarratt_method([1, 0, 0, -1], 1.5 + 0.5i, 1e-12, 50, 'double');
%       [r_s, it_s, ok_s] = jarratt_method([1, 0, 0, -1], [1+1i, -1-1i], 1e-5, 50, 'single');
%       [r_n, it_n]       = jarratt_method([1, 0, 0, -1], 1.5 + 0.5i, 1e-12, 50, 'double', 'newton');

    if nargin < 5 || isempty(precision), precision = 'double'; end
    if nargin < 6 || isempty(method), method = 'jarratt'; end

    is_single = strcmpi(precision, 'single') || strcmpi(precision, 'complex64');
    if is_single
        cls = 'single';
        if nargin < 3 || isempty(tol), tol = 1e-5; end
        c = complex(single(real(coeffs)), single(imag(coeffs)));
        z = complex(single(real(z0)), single(imag(z0)));
        eps_guard = single(1e-30);
    else
        cls = 'double';
        if nargin < 3 || isempty(tol), tol = 1e-12; end
        c = complex(double(real(coeffs)), double(imag(coeffs)));
        z = complex(double(real(z0)), double(imag(z0)));
        eps_guard = double(1e-300);
    end
    if nargin < 4 || isempty(max_iter), max_iter = 100; end

    tol_c = cast(tol, cls);
    two_thirds = cast(2 / 3, cls);
    half_c = cast(0.5, cls);
    three_c = cast(3, cls);

    iters = zeros(size(z), 'int32');
    converged = false(size(z));
    active = true(size(z));

    % Zapis historii iteracji tylko dla pojedynczego punktu startowego
    save_hist = isscalar(z);
    if save_hist
        history = complex(zeros(1, max_iter + 1, cls));
        history(1) = z;
        h_len = 1;
    else
        history = [];
    end

    % Glowna petla iteracyjna (zwektoryzowana po aktywnych punktach)
    for k = 1:max_iter
        if ~any(active(:))
            break;
        end

        za = z(active);
        [wa, dwa] = horner_eval(c, za, cls);
        bad = (abs(dwa) < eps_guard) | ~isfinite(wa) | ~isfinite(dwa);

        if strcmpi(method, 'newton')
            step = wa ./ dwa;
        else
            u = wa ./ dwa;
            ya = za - two_thirds * u;
            [~, dwya] = horner_eval(c, ya, cls);
            denom = three_c * dwya - dwa;
            bad = bad | (abs(denom) < eps_guard) | ~isfinite(dwya);
            step = half_c * ((three_c * dwya + dwa) ./ denom) .* u;
        end

        bad = bad | ~isfinite(step);
        z_new = za - step;

        % Warunek stopu: maly krok wzgledny
        done_local = ~bad & (abs(step) <= tol_c * max(cast(1, cls), abs(z_new)));

        idx = find(active);
        z(idx(~bad)) = z_new(~bad);
        iters(idx) = int32(k);
        converged(idx(done_local)) = true;
        active(idx(done_local | bad)) = false;

        if save_hist
            h_len = h_len + 1;
            history(h_len) = z;
        end
    end

    z_out = z;
    if save_hist
        history = history(1:h_len);
    end
end
