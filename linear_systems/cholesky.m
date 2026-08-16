function L = cholesky(A)

    n = size(A,1);

    % Check that A is square
    if size(A,2) ~= n
        error('Matrix must be square.');
    end

    % Check symmetry
    if norm(A - A','fro') > 1e-12
        error('Matrix must be symmetric.');
    end

    % Initialize L
    L = zeros(n);

    % Cholesky factorization
    for j = 1:n

        % Compute diagonal element
        diagonal_value = A(j,j) - ...
            L(j,1:j-1) * L(j,1:j-1)';

        % Positive definiteness check
        if diagonal_value <= 0
            error('Matrix is not positive definite.');
        end

        L(j,j) = sqrt(diagonal_value);

        % Compute entries below diagonal
        for i = j+1:n

            L(i,j) = ...
                (A(i,j) - ...
                L(i,1:j-1) * L(j,1:j-1)') ...
                / L(j,j);

        end

    end

end