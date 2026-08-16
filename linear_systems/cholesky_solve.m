function x = cholesky_solve(L,b)

    n = length(b);

    % Forward substitution: Ly = b
    y = zeros(n,1);

    for i = 1:n

        y(i) = (b(i) - ...
            L(i,1:i-1)*y(1:i-1)) / L(i,i);

    end

    % Back substitution: L' x = y
    x = zeros(n,1);

    for i = n:-1:1

        x(i) = (y(i) - ...
            L(i+1:n,i)'*x(i+1:n)) / L(i,i);

    end

end
