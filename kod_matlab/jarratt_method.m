function [z, iters, hist] = jarratt_method(coeffs, z0, tol, max_iter, prec, metoda)
% JARRATT_METHOD Wyznacza zera wielomianu w C metoda Jarratta (4. rzedu).
%
%   Wzor metody Jarratta:
%       y_k     = z_k - (2/3) * w(z_k) / w'(z_k)
%       z_{k+1} = z_k - (1/2) * (3*w'(y_k) + w'(z_k)) / (3*w'(y_k) - w'(z_k)) * w(z_k)/w'(z_k)
%
%   Wejscie:
%       coeffs   - wspolczynniki wielomianu [a_n, ..., a_0]
%       z0       - punkt startowy lub macierz punktow startowych w C
%       tol      - tolerancja stopu (domyslnie 1e-12 dla double, 1e-5 dla single)
%       max_iter - maksymalna liczba iteracji (domyslnie 100)
%       prec     - 'double' (complex128) lub 'single' (complex64)
%       metoda   - 'jarratt' (domyslnie) lub 'newton' (do porownan)
%
%   Wyjscie:
%       z        - wyznaczone przyblizenia zer (taki sam rozmiar jak z0)
%       iters    - liczba iteracji wykonanych dla kazdego punktu
%       hist     - historia kolejnych przyblizen (gdy z0 jest jedna liczba)
%
%   Przyklad wywolania:
%       [r, it, h] = jarratt_method([1, 0, 0, -1], 1.5 + 0.5i, 1e-12, 50, 'double');
%       [r, it]    = jarratt_method([1, 0, 0, -1], 1.5 + 0.5i, 1e-5, 50, 'single');
%       [r, it, h] = jarratt_method([1, 0, 0, -1], 1.5 + 0.5i, 1e-12, 50, 'double', 'newton');

    % Krok 1: Ustawienie wartosci domyslnych dla opcjonalnych argumentow
    if nargin < 5 || isempty(prec),     prec = 'double';    end
    if strcmpi(prec, 'complex64'),      prec = 'single';    end
    if strcmpi(prec, 'complex128'),     prec = 'double';    end
    if nargin < 6 || isempty(metoda),   metoda = 'jarratt'; end
    if nargin < 3 || isempty(tol)
        if strcmpi(prec, 'single'), tol = 1e-5; else, tol = 1e-12; end
    end
    if nargin < 4 || isempty(max_iter), max_iter = 100;     end

    % Krok 2: Rzutowanie danych do wybranej precyzji (complex64 lub complex128)
    c = complex(cast(real(coeffs), prec), cast(imag(coeffs), prec));
    z = complex(cast(real(z0), prec), cast(imag(z0), prec));

    % Krok 3: Przygotowanie tablic wynikowych i maski aktywnych punktow
    iters   = zeros(size(z));       % licznik iteracji dla kazdego punktu
    aktywne = true(size(z));        % true = ten punkt nadal wymaga iteracji
    hist    = z(1);                 % historia przyblizen (uzywana dla skalarnego z0)

    % Krok 4: Glowna petla iteracyjna (zwektoryzowana po wszystkich punktach naraz)
    for k = 1:max_iter
        za = z(aktywne);                            % bierzemy tylko niezbiezne punkty
        [w, dw] = horner_eval(c, za, prec);         % liczymy w(z) i w'(z) Hornerem

        % Obliczamy krok (Jarratta 4. rzedu albo Newtona 2. rzedu)
        u = w ./ dw;                                % iloraz Newtona w(z)/w'(z)
        if strcmpi(metoda, 'newton')
            krok = u;                               % krok klasycznej metody Newtona
        else
            y = za - (2/3) * u;                     % punkt posredni y_k Jarratta
            [~, dwy] = horner_eval(c, y, prec);     % pochodna w'(y_k) Hornerem
            krok = 0.5 * ((3*dwy + dw) ./ (3*dwy - dw)) .* u; % krok Jarratta
        end

        % Sprawdzamy brak dzielenia przez 0 (NaN/Inf) oraz kryterium zbieznosci
        ok = isfinite(krok);                        % false jesli mianownik byl 0
        z_nowe = za - krok;                         % nowe przyblizenie z_{k+1}
        zbiezne = ok & (abs(krok) <= tol * max(1, abs(z_nowe)));

        % Wpisujemy wyniki z powrotem do pelnej tablicy z
        idx = find(aktywne);
        z(idx(ok)) = z_nowe(ok);
        iters(idx) = k;
        aktywne(idx(zbiezne | ~ok)) = false;        % zamrazamy zakonczone punkty

        if isscalar(z), hist(end + 1) = z; end %#ok<AGROW>
        if ~any(aktywne(:)), break; end             % przerwij, gdy wszystkie gotowe
    end
end
