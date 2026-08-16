clear;
clc;

format long e

n_values = 2:12;

condition_numbers = zeros(length(n_values),1);
forward_errors = zeros(length(n_values),1);
residuals = zeros(length(n_values),1);

for k = 1:length(n_values)

    n = n_values(k);

    % Hilbert matrix
    A = hilb(n);

    % Known solution
    x_true = ones(n,1);

    % Right-hand side
    b = A*x_true;

    % Solve using GEPP
    x_calc = gaussian_elimination_pivot(A,b);

    % Measurements
    condition_numbers(k) = condition_number(A);

    forward_errors(k) = ...
        relative_forward_error(x_calc,x_true);

    residuals(k) = ...
        relative_residual(A,x_calc,b);

end

% Results table
Results = table(n_values', ...
    condition_numbers, ...
    forward_errors, ...
    residuals, ...
    'VariableNames', ...
    {'MatrixSize','ConditionNumber','ForwardError','Residual'});

disp(Results)

figure;

loglog(condition_numbers,forward_errors,'o-');

xlabel('Condition Number \kappa(A)');
ylabel('Relative Forward Error');

title('Effect of Conditioning on Solution Accuracy');

grid on;

figure;

semilogy(n_values,condition_numbers,'o-');

xlabel('Matrix Size n');
ylabel('Condition Number \kappa(A)');

title('Condition Number of Hilbert Matrices');

grid on;
