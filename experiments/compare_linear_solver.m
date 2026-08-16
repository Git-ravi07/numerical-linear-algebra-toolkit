clear;
clc;

format long e

% Test matrix
A = [1e-14  1  1;
     1      1  2;
     1      2  4];

% Known exact solution
x_true = [1; 2; 3];

% Right-hand side
b = A*x_true;


% =========================================================
% Compute solutions
% =========================================================

% Naive Gaussian elimination
x_naive = gaussian_elimination(A,b);

% Gaussian elimination with partial pivoting
x_gepp = gaussian_elimination_pivot(A,b);

% LU decomposition with partial pivoting
[L,U,p] = lu_decomposition(A);
x_lu = lu_solve(L,U,p,b);

% MATLAB reference solution
x_matlab = A\b;


% =========================================================
% Display solutions
% =========================================================

fprintf('\nComputed solutions:\n\n');

disp('True solution:')
disp(x_true)

disp('Naive Gaussian Elimination:')
disp(x_naive)

disp('GEPP:')
disp(x_gepp)

disp('LU:')
disp(x_lu)

disp('MATLAB A\b:')
disp(x_matlab)


% =========================================================
% Forward errors
% =========================================================

error_naive = relative_forward_error(x_naive,x_true);

error_gepp = relative_forward_error(x_gepp,x_true);

error_lu = relative_forward_error(x_lu,x_true);

error_matlab = relative_forward_error(x_matlab,x_true);

fprintf('\nRelative forward errors:\n\n');

fprintf('Naive GE : %.6e\n',error_naive);
fprintf('GEPP     : %.6e\n',error_gepp);
fprintf('LU       : %.6e\n',error_lu);
fprintf('MATLAB   : %.6e\n',error_matlab);


% =========================================================
% Relative residuals
% =========================================================

residual_naive = relative_residual(A,x_naive,b);

residual_gepp = relative_residual(A,x_gepp,b);

residual_lu = relative_residual(A,x_lu,b);

residual_matlab = relative_residual(A,x_matlab,b);

fprintf('\nRelative residuals:\n\n');

fprintf('Naive GE : %.6e\n',residual_naive);
fprintf('GEPP     : %.6e\n',residual_gepp);
fprintf('LU       : %.6e\n',residual_lu);
fprintf('MATLAB   : %.6e\n',residual_matlab);


% =========================================================
% Condition number
% =========================================================

kappa = condition_number(A);

fprintf('\nCondition number:\n');
fprintf('kappa(A) = %.6e\n',kappa);


% =========================================================
% LU factorization verification
% =========================================================

P = eye(size(A));
P = P(p,:);

lu_factorization_error = norm(P*A - L*U,'fro');

fprintf('\nLU factorization error:\n');
fprintf('||PA - LU||_F = %.6e\n',lu_factorization_error);


% =========================================================
% Final results table
% =========================================================

Method = ["Naive GE";
          "GEPP";
          "LU";
          "MATLAB"];

ForwardError = [error_naive;
                error_gepp;
                error_lu;
                error_matlab];

Residual = [residual_naive;
            residual_gepp;
            residual_lu;
            residual_matlab];

Results = table(Method,ForwardError,Residual);

disp(' ')
disp('===== FINAL RESULTS =====')
disp(Results)