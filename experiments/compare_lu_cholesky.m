clear;
clc;

format long e

n_values = 10:10:100;

lu_times = zeros(length(n_values),1);
chol_times = zeros(length(n_values),1);

lu_errors = zeros(length(n_values),1);
chol_errors = zeros(length(n_values),1);

for k = 1:length(n_values)

    n = n_values(k);

    % Generate random matrix
    B = randn(n);

    % Construct SPD matrix
    A = B'*B + n*eye(n);

    % Known solution
    x_true = ones(n,1);

    b = A*x_true;


    % ==========================
    % LU
    % ==========================

    tic;

    [L,U,p] = lu_decomposition(A);

    x_lu = lu_solve(L,U,p,b);

    lu_times(k) = toc;

    lu_errors(k) = ...
        relative_forward_error(x_lu,x_true);


    % ==========================
    % Cholesky
    % ==========================

    tic;

    L_chol = cholesky(A);

    x_chol = cholesky_solve(L_chol,b);

    chol_times(k) = toc;

    chol_errors(k) = ...
        relative_forward_error(x_chol,x_true);

end

Results = table(n_values', ...
    lu_times, ...
    chol_times, ...
    lu_errors, ...
    chol_errors, ...
    'VariableNames', ...
    {'MatrixSize','LU_Time','Cholesky_Time', ...
     'LU_Error','Cholesky_Error'});

disp(Results)

figure;

plot(n_values,lu_times,'o-', ...
     n_values,chol_times,'s-');

xlabel('Matrix Size n');
ylabel('Execution Time (seconds)');

title('LU vs Cholesky Runtime');

legend('LU','Cholesky');

grid on;

