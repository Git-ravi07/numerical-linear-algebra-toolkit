clear;
clc;

format long e

n_values = [10 20 40 80 120];

my_times = zeros(length(n_values),1);
matlab_times = zeros(length(n_values),1);

my_errors = zeros(length(n_values),1);
matlab_errors = zeros(length(n_values),1);

for k = 1:length(n_values)

    n = n_values(k);

    A = randn(n);
    x_true = ones(n,1);
    b = A*x_true;


    % ==========================
    % Our implementation
    % ==========================

    tic;

    [L,U,p] = lu_decomposition(A);
    x_my = lu_solve(L,U,p,b);

    my_times(k) = toc;


    % ==========================
    % MATLAB
    % ==========================

    tic;

    x_matlab = A\b;

    matlab_times(k) = toc;


    % ==========================
    % Errors
    % ==========================

    my_errors(k) = ...
        relative_forward_error(x_my,x_true);

    matlab_errors(k) = ...
        relative_forward_error(x_matlab,x_true);

end

Results = table(n_values', ...
    my_times, ...
    matlab_times, ...
    my_errors, ...
    matlab_errors, ...
    'VariableNames', ...
    {'MatrixSize','MyLUTime','MATLABTime', ...
     'MyLUError','MATLABError'});

disp(Results)

figure;

loglog(n_values,my_times,'o-', ...
       n_values,matlab_times,'s-');

xlabel('Matrix Size n');
ylabel('Execution Time (seconds)');

title('From-Scratch LU vs MATLAB');

legend('My LU','MATLAB A\b');

grid on;