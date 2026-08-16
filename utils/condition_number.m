function kappa = condition_number(A)

    kappa = norm(A,2) * norm(inv(A),2);

end
