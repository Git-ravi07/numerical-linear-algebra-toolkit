function x = lu_solve(L, U, p, b)

    n = length(b);

    % Apply permutation
    bp = b(p);

    % Forward substitution: Ly = Pb
    y = zeros(n,1);

    for i = 1:n

        y(i) = bp(i) - L(i,1:i-1) * y(1:i-1);

    end

    % Back substitution: Ux = y
    x = zeros(n,1);

    for i = n:-1:1

        x(i) = (y(i) - U(i,i+1:n) * x(i+1:n)) ...
               / U(i,i);

    end

end