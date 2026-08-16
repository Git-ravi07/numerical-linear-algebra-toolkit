function err = relative_residual(A, x_calc, b)

    err = norm(A * x_calc - b, 2) / ...
          (norm(A, 'fro') * norm(x_calc, 2));

end