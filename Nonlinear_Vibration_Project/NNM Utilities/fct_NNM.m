function y = fct_NNM(t,x)

    M = [1 0;
         0 1];
    K = [2e4 -1e4;
         -1e4 2e4];
    % Nonlinearities
    Knl5 = [2.7e5 0;
            0     0];
    Knl3 = [0    0;
            0 3.3e6];
    Knl2 = [0    0;
            0 1.8e5];

    q  = x(1:2);
    dq = x(3:4);

    ddq = M \ ( - K*q - Knl2*(q.^2) - Knl3*(q.^3) - Knl5*(q.^5) );

    y = [dq; ddq];
end