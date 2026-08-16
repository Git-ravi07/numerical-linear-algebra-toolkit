function loss = orthogonality_loss(Q)

    n = size(Q, 2);

    loss = norm(Q' * Q - eye(n), 2);

end