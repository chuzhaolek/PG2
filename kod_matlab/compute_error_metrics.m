function metrics = compute_error_metrics(coeffs, z_approx, z_exact, history)
% COMPUTE_ERROR_METRICS Oblicza zestaw metryk bledow numerycznych dla zer wielomianu.
%
%   metrics = COMPUTE_ERROR_METRICS(coeffs, z_approx, z_exact, history)
%   porownuje przyblizone pierwiastki z_approx z wartosciami referencyjnymi
%   z_exact (analitycznymi lub z funkcji wbudowanej roots) przy uzyciu
%   szesciu metryk numerycznych poznanych na wykladzie:
%     1. Blad bezwzgledny:        e_abs = |z_approx - z_exact|
%     2. Blad wzgledny:           e_rel = |z_approx - z_exact| / |z_exact|
%     3. Blad rezydualny:         e_res = |w(z_approx)|
%     4. Blad wsteczny (Adams):   e_bwd = |w(z_approx)| / sum(|a_k| * |z_approx|^k)
%     5. Wskaznik uwarunkowania:  kappa = sum(|a_k| * |z_exact|^k) / (|z_exact * w'(z_exact)|)
%     6. Empiryczny rzad zbieznosci (EOC) na podstawie historii iteracji history.
%
%   Wejscie:
%       coeffs   - wektor wspolczynnikow wielomianu [a_n, ..., a_0].
%       z_approx - wektor wyznaczonych przyblizen pierwiastkow.
%       z_exact  - wektor pierwiastkow dokladnych / referencyjnych.
%       history  - (opcjonalnie) wektor kolejnych przyblizen z_0, z_1, ..., z_k
%                  dla pojedynczego pierwiastka (do estymacji EOC).
%
%   Wyjscie:
%       metrics  - struktura z polami:
%                  .z_approx_matched - z_approx dopasowane kolejnoscia do z_exact,
%                  .z_exact          - wektor referencyjny,
%                  .abs_err          - wektor bledow bezwzglednych,
%                  .rel_err          - wektor bledow wzglednych,
%                  .residual         - wektor bledow rezydualnych |w(z)|,
%                  .backward_err     - wektor bledow wstecznych (wzglednych),
%                  .cond_root        - wskazniki uwarunkowania pierwiastkow,
%                  .max_abs_err      - maksimum bledu bezwzglednego,
%                  .max_rel_err      - maksimum bledu wzglednego,
%                  .max_residual     - maksimum rezyduum,
%                  .max_backward_err - maksimum bledu wstecznego,
%                  .rms_abs_err      - blad sredniokwadratowy (RMS),
%                  .eoc_seq          - ciag estymacji rzedu zbieznosci p_k,
%                  .eoc_estimate     - koncowa estymacja rzedu zbieznosci.
%
%   Przyklad:
%       m = compute_error_metrics([1, 0, 0, -1], r_jarratt, roots([1, 0, 0, -1]));
%
%   Zobacz tez: JARRATT_METHOD, JARRATT_ALL_ROOTS, HORNER_EVAL.

    if nargin < 4
        history = [];
    end

    c = double(coeffs(:).');
    za = double(z_approx(:));
    ze = double(z_exact(:));

    % Dopasowanie pierwiastkow za do ze (minimalizacja sumy odleglosci — zachlanne
    % z optymalizacja zamian par, bez koniecznosci dodatkowych toolboxow)
    n_ref = numel(ze);
    if numel(za) == n_ref && n_ref > 1
        za_matched = match_roots_1to1(za, ze);
    elseif isscalar(za) && n_ref >= 1
        [~, idx_near] = min(abs(ze - za));
        ze = ze(idx_near);
        za_matched = za;
    else
        za_matched = za;
    end

    % 1. Blad bezwzgledny
    abs_err = abs(za_matched - ze);

    % 2. Blad wzgledny (ochrona przed z_exact == 0)
    denom_rel = abs(ze);
    rel_err = abs_err ./ denom_rel;
    rel_err(denom_rel == 0) = abs_err(denom_rel == 0);

    % 3. Blad rezydualny oraz 4. Blad wsteczny (obliczane w precyzji double)
    [w_val, ~] = horner_eval(c, za_matched, 'double');
    residual = abs(w_val);

    % Wartosc sum(|a_k| * |z|^k) za pomoca schematu Hornera
    p_abs_approx = horner_abs_eval(c, za_matched);
    backward_err = residual ./ p_abs_approx;
    backward_err(p_abs_approx == 0) = 0;

    % 5. Wskaznik uwarunkowania pierwiastka: sum(|a_k|*|r|^k) / (|r| * |w'(r)|)
    [~, dw_exact] = horner_eval(c, ze, 'double');
    p_abs_exact = horner_abs_eval(c, ze);
    denom_cond = max(1, abs(ze)) .* abs(dw_exact);
    cond_root = p_abs_exact ./ denom_cond;
    cond_root(abs(dw_exact) == 0) = Inf;

    % 6. Empiryczny rzad zbieznosci (EOC) na podstawie historii iteracji
    % (wyznaczany w fazie monotonicznego spadku bledu, przed plateau zaokraglen)
    eoc_seq = [];
    eoc_estimate = NaN;
    if ~isempty(history) && numel(history) >= 4
        h = double(history(:));
        if isscalar(ze)
            target = ze;
        else
            [~, i_near] = min(abs(ze - h(end)));
            target = ze(i_near);
        end
        errs = abs(h - target);
        % Przyciecie ciagu w momencie osiagniecia plateau bledu lub zera maszynowego
        floor_err = max(1e-15 * max(1, abs(target)), 5 * min(errs));
        n_clean = numel(errs);
        for k_e = 2:numel(errs)
            if errs(k_e) <= 1e-15 * max(1, abs(target)) || errs(k_e) >= 0.995 * errs(k_e - 1)
                n_clean = k_e - 1;
                break;
            end
        end
        errs_clean = errs(1:n_clean);
        % Jesli zostalo co najmniej 4 elementy, odrzuc koncowy szum blisko plateau
        if numel(errs_clean) >= 5
            above_floor = find(errs_clean >= floor_err);
            if numel(above_floor) >= 3
                errs_clean = errs_clean(1:above_floor(end));
            end
        end
        if numel(errs_clean) >= 3
            num_log = log(errs_clean(3:end) ./ errs_clean(2:end-1));
            den_log = log(errs_clean(2:end-1) ./ errs_clean(1:end-2));
            ok_ratio = isfinite(num_log) & isfinite(den_log) & (abs(den_log) > 1e-12);
            eoc_seq = num_log(ok_ratio) ./ den_log(ok_ratio);
            if ~isempty(eoc_seq)
                eoc_estimate = eoc_seq(end);
            end
        end
    end

    metrics = struct();
    metrics.z_approx_matched = za_matched;
    metrics.z_exact = ze;
    metrics.abs_err = abs_err;
    metrics.rel_err = rel_err;
    metrics.residual = residual;
    metrics.backward_err = backward_err;
    metrics.cond_root = cond_root;
    metrics.max_abs_err = max(abs_err);
    metrics.max_rel_err = max(rel_err);
    metrics.max_residual = max(residual);
    metrics.max_backward_err = max(backward_err);
    metrics.rms_abs_err = sqrt(mean(abs_err .^ 2));
    metrics.eoc_seq = eoc_seq;
    metrics.eoc_estimate = eoc_estimate;
end

function p_abs = horner_abs_eval(c, z)
% HORNER_ABS_EVAL Oblicza sum(|a_k| * |z|^k) schematem Hornera.
    ac = abs(c);
    az = abs(z);
    p_abs = repmat(ac(1), size(az));
    for k = 2:numel(ac)
        p_abs = p_abs .* az + ac(k);
    end
end

function matched = match_roots_1to1(za, ze)
% MATCH_ROOTS_1TO1 Dopasowuje wektor za do ze minimalizujac sume odleglosci.
    n = numel(ze);
    D = abs(za(:) - ze(:).'); % macierz odleglosci n x n (za w wierszach, ze w kolumnach)

    % Krok 1: inicjalizacja zachlanna po najmniejszych odleglosciach
    perm = zeros(n, 1);
    used_row = false(n, 1);
    used_col = false(n, 1);
    for step = 1:n
        D_masked = D;
        D_masked(used_row, :) = Inf;
        D_masked(:, used_col) = Inf;
        [~, lin_idx] = min(D_masked(:));
        [r_idx, c_idx] = ind2sub([n, n], lin_idx);
        perm(c_idx) = r_idx;
        used_row(r_idx) = true;
        used_col(c_idx) = true;
    end

    % Krok 2: lokalne ulepszanie (2-opt) do zbieznosci
    improved = true;
    while improved
        improved = false;
        for i = 1:n-1
            for j = i+1:n
                curr_cost = D(perm(i), i) + D(perm(j), j);
                swap_cost = D(perm(j), i) + D(perm(i), j);
                if swap_cost + 1e-15 < curr_cost
                    tmp = perm(i);
                    perm(i) = perm(j);
                    perm(j) = tmp;
                    improved = true;
                end
            end
        end
    end

    matched = za(perm);
end
