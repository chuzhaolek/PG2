function [w, dw] = horner_eval(coeffs, z, prec)
% HORNER_EVAL Oblicza wartosc wielomianu w(z) i pochodnej w'(z) schematem Hornera.
%
%   Wejscie:
%       coeffs - wspolczynniki wielomianu [a_n, a_{n-1}, ..., a_0]
%       z      - punkt lub macierz punktow zespolonych (dziala wektorowo)
%       prec   - precyzja: 'double' (domyslnie, complex128) lub 'single' (complex64)
%
%   Wyjscie:
%       w      - wartosc wielomianu w(z)
%       dw     - wartosc pierwszej pochodnej w'(z)
%
%   Przyklad wywolania:
%       [w, dw] = horner_eval([1, 0, 0, -1], 1 + 1i, 'double');
%       [w, dw] = horner_eval([1, 0, 0, -1], [0, 1+1i], 'single');

    % Krok 1: Domyslna precyzja to 'double' (obslugujemy tez nazwy complex64/128)
    if nargin < 3 || isempty(prec), prec = 'double'; end
    if strcmpi(prec, 'complex64'),  prec = 'single'; end
    if strcmpi(prec, 'complex128'), prec = 'double'; end

    % Krok 2: Zamieniamy dane na zadana precyzje zespolona (single albo double)
    c = complex(cast(real(coeffs), prec), cast(imag(coeffs), prec));
    z = complex(cast(real(z), prec), cast(imag(z), prec));

    % Krok 3: Inicjalizacja zmiennych dla uogolnionego schematu Hornera
    w  = c(1) * ones(size(z), prec);    % w(z) startuje od wspolczynnika a_n
    dw = complex(zeros(size(z), prec)); % w'(z) startuje od 0

    % Krok 4: Petla Hornera — w jednym przebiegu liczy w(z) oraz w'(z)
    for k = 2:numel(c)
        dw = dw .* z + w;               % aktualizacja pochodnej
        w  = w  .* z + c(k);            % aktualizacja wartosci wielomianu
    end
end
