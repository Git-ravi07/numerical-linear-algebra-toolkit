function err = relative_forward_error(x_calc, x_true)

    err = norm(x_calc - x_true, 2) / norm(x_true, 2);

end