function x = gaussian_elimination(A, b)

    n = length(b);

    % Forward elimination
    for k = 1:n-1

        for i = k+1:n

            m = A(i,k) / A(k,k);

            A(i,k:end) = A(i,k:end) - m * A(k,k:end);

            b(i) = b(i) - m * b(k);

        end

    end

    % Back substitution
    x = zeros(n,1);

    for i = n:-1:1

        x(i) = (b(i) - A(i,i+1:n) * x(i+1:n)) / A(i,i);

    end

end