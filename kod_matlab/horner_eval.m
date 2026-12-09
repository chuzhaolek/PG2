function [w, dw, err_bound, cond_eval] = horner_eval(coeffs, z, precision)
% HORNER_EVAL Uogolniony schemat Hornera dla wielomianu i jego pochodnej w C.
%
%   [w, dw, err_bound, cond_eval] = HORNER_EVAL(coeffs, z, precision)
%   oblicza wartosc wielomianu w(z) = a_n*z^n + ... + a_1*z + a_0 oraz jego
%   pierwszej pochodnej w'(z) w dowolnych punktach zespolonych z (skalar,
%   wektor lub macierz) za pomoca zwektoryzowanego uogolnionego schematu
%   Hornera. Opcjonalnie wyznacza a posteriori ograniczenie bledu zaokraglen
%   (running error bound wg Adamsa/Highama) oraz wskaznik uwarunkowania
%   ewaluacji wielomianu.
%
%   Wejscie:
%       coeffs    - wektor wspolczynnikow wielomianu [a_n, a_{n-1}, ..., a_0]
%                   (zgodnie z konwencja MATLAB-a, od najwyzszej potegi).
%       z         - skalar, wektor lub macierz punktow zespolonych (lub rzecz.).
%       precision - (opcjonalnie) precyzja arytmetyki:
%                   'double' lub 'complex128' (domyslnie) - 128-bitowa zespolona,
%                   'single' lub 'complex64'              - 64-bitowa zespolona.
%
%   Wyjscie:
%       w         - wartosci wielomianu w(z) o rozmiarze takim jak z.
%       dw        - wartosci pierwszej pochodnej w'(z) o rozmiarze takim jak z.
%       err_bound - ograniczenie bledu zaokraglen ewaluacji w(z) (schemat
%                   Adamsa/Highama: mu(z) * u, gdzie u = eps/2).
%       cond_eval - wskaznik uwarunkowania ewaluacji:
%                   kappa(w, z) = sum(|a_k| * |z|^k) / |w(z)|.
%
%   Przyklad:
%       [w, dw, eb, k] = horner_eval([1, 0, 0, -1], 1 + 1i, 'double');
%
%   Zobacz tez: JARRATT_METHOD, JARRATT_ALL_ROOTS, COMPUTE_ERROR_METRICS.

    if nargin < 3 || isempty(precision)
        precision = 'double';
    end

    % Dobor precyzji arytmetyki zmiennoprzecinkowej (complex64 vs complex128)
    cls = resolve_precision_class(precision);
    c = cast_complex(coeffs(:).', cls);
    z = cast_complex(z, cls);

    n_coeffs = numel(c);
    if n_coeffs == 0
        error('horner_eval:EmptyCoeffs', 'Wektor wspolczynnikow nie moze byc pusty.');
    end

    % Inicjalizacja w zadanej precyzji (pelna wektoryzacja po z)
    w = repmat(c(1), size(z));
    dw = zeros(size(z), cls);
    dw = complex(dw, dw);

    need_extra = (nargout >= 3);
    if need_extra
        abs_z = abs(z);
        abs_c = abs(c);
        % Wersja Hornera dla sumy modulow: p_abs(z) = sum(|a_k| * |z|^k)
        p_abs = repmat(abs_c(1), size(z));
        % Running error bound (Higham, Accuracy and Stability, Algorithm 5.1)
        mu = repmat(abs_c(1) * cast(0.5, cls), size(z));
    end

    % Uogolniony schemat Hornera: jednoczesne obliczanie w(z) i w'(z)
    for k = 2:n_coeffs
        dw = dw .* z + w;
        w = w .* z + c(k);
        if need_extra
            p_abs = p_abs .* abs_z + abs_c(k);
            mu = mu .* abs_z + abs(w);
        end
    end

    if need_extra
        % Jednostka zaokraglenia u = eps / 2 (dla liczb zespolonych czynnik
        % bezpieczenstwa uwzglednia arytmetyke zespolona: ok. 2*sqrt(2)*u)
        u_unit = cast(eps(cls) / 2, cls);
        err_bound = (cast(2, cls) * mu - abs(w)) * u_unit;

        % Wskaznik uwarunkowania ewaluacji
        abs_w = abs(w);
        cond_eval = p_abs ./ abs_w;
        cond_eval(abs_w == 0) = cast(Inf, cls);
    end
end

function cls = resolve_precision_class(precision)
% RESOLVE_PRECISION_CLASS Mapuje nazwe precyzji na typ MATLAB ('double'/'single').
    p = lower(strtrim(char(precision)));
    switch p
        case {'double', 'complex128'}
            cls = 'double';
        case {'single', 'complex64'}
            cls = 'single';
        otherwise
            error('horner_eval:InvalidPrecision', ...
                'Nieznana precyzja "%s". Uzyj ''double''/''complex128'' lub ''single''/''complex64''.', p);
    end
end

function out = cast_complex(x, cls)
% CAST_COMPLEX Rzutuje tablice x na zespolony typ 'double' lub 'single'.
    if strcmp(cls, 'single')
        out = complex(single(real(x)), single(imag(x)));
    else
        out = complex(double(real(x)), double(imag(x)));
    end
end
