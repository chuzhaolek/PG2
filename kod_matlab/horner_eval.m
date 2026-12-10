function [w, dw] = horner_eval(coeffs, z, precision)
% HORNER_EVAL Uogolniony schemat Hornera dla wielomianu i jego pochodnej.
%
%   [w, dw] = HORNER_EVAL(coeffs, z, precision)
%   oblicza jednoczesnie wartosc wielomianu w(z) oraz jego pierwszej pochodnej
%   w'(z) w punktach zespolonych z (skalar, wektor lub macierz) bez uzycia
%   obliczen symbolicznych.
%
%   Wejscie:
%       coeffs    - wektor wspolczynnikow [a_n, a_{n-1}, ..., a_0]
%       z         - punkt lub tablica punktow zespolonych
%       precision - (opcjonalnie) 'double' (domyslnie, complex128) lub
%                   'single' (complex64)
%
%   Wyjscie:
%       w         - wartosci wielomianu w(z)
%       dw        - wartosci pochodnej w'(z)
%
%   Przyklad wywolania:
%       [w, dw] = horner_eval([1, 0, 0, -1], 1 + 1i, 'double');
%       [w_s, dw_s] = horner_eval([1, -1, -3, 5, -2], [0, 1+1i, -2], 'single');

    if nargin < 3 || isempty(precision)
        precision = 'double';
    end

    % Rzutowanie danych do wybranej precyzji (single = complex64, double = complex128)
    if strcmpi(precision, 'single') || strcmpi(precision, 'complex64')
        c = complex(single(real(coeffs)), single(imag(coeffs)));
        z = complex(single(real(z)), single(imag(z)));
        dw = complex(zeros(size(z), 'single'));
    else
        c = complex(double(real(coeffs)), double(imag(coeffs)));
        z = complex(double(real(z)), double(imag(z)));
        dw = complex(zeros(size(z), 'double'));
    end

    % Uogolniony schemat Hornera (zwektoryzowany po wszystkich elementach z)
    w = repmat(c(1), size(z));
    for k = 2:numel(c)
        dw = dw .* z + w;
        w = w .* z + c(k);
    end
end
