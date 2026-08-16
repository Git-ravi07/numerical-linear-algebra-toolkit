function [L, U, p] = lu_decomposition(A)

    n = size(A, 1);

    % Initialize permutation vector
    p = (1:n)';

    % Start with U = A
    U = A;

    % Initialize L
    L = eye(n);

    % Gaussian elimination
    for k = 1:n-1

        % Find pivot
        [~, pivot] = max(abs(U(k:n, k)));

        pivot = pivot + k - 1;

        % Check for singularity
        if U(pivot, k) == 0
            error('Matrix is singular.');
        end

        % Swap rows
        if pivot ~= k

            U([k pivot], :) = U([pivot k], :);

            % Swap previously computed multipliers in L
            if k > 1
                L([k pivot], 1:k-1) = ...
                    L([pivot k], 1:k-1);
            end

            % Record permutation
            p([k pivot]) = p([pivot k]);

        end

        % Elimination
        for i = k+1:n

            m = U(i,k) / U(k,k);

            % Store multiplier in L
            L(i,k) = m;

            % Eliminate
            U(i,k:end) = ...
                U(i,k:end) - m * U(k,k:end);

        end

    end

    % Final pivot check
    if U(n,n) == 0
        error('Matrix is singular.');
    end

end