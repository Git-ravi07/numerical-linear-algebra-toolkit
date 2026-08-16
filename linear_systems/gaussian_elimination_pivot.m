function x = gaussian_elimination_pivot(A, b)

    n = length(b);

    % Forward elimination
    for k = 1:n-1

        % Find the row with the largest pivot
        [~, p] = max(abs(A(k:n, k)));

        % Convert local index to actual row index
        p = p + k - 1;

        % Check for singular matrix
        if A(p,k) == 0
            error('Matrix is singular.');
        end

        % Swap rows if necessary
        if p ~= k
            A([k p], :) = A([p k], :);
            b([k p]) = b([p k]);
        end

        % Eliminate entries below pivot
        for i = k+1:n

            m = A(i,k) / A(k,k);

            A(i,k:end) = A(i,k:end) - m * A(k,k:end);

            b(i) = b(i) - m * b(k);

        end

    end

    % Check final pivot
    if A(n,n) == 0
        error('Matrix is singular.');
    end

    % Back substitution
    x = zeros(n,1);

    for i = n:-1:1

        x(i) = (b(i) - A(i,i+1:n) * x(i+1:n)) / A(i,i);

    end

end