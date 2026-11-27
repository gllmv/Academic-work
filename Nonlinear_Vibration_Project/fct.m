function y = fct(t,x,T,F)

    M = [1 0; 
         0 1];
    C = [3 -1;
        -1 3];
    K = [2e4 -1e4;
        -1e4 2e4];
    Knl5 = [2.7e5  0;
            0      0];
    Knl3 = [0      0;
            0  3.3e6];
    Knl2 = [0      0;
            0  1.8e5];
                       % <- add semicolon if you like
    fext = F*cos(2*pi*t/T);                % forcing term

    q  = x(1:2);2.;
    dq = x(3:4);

    % everything as column vectors, element-wise powers
    ddq = M \ ( -C*dq - K*q ...
                - Knl2*(q.^2) ...
                - Knl3*(q.^3) ...
                - Knl5*(q.^5) ...
                + fext );                  % <- add forcing here
    %disp(dq);
    %disp(ddq);

    y = [dq; ddq];                         % 4×1 column vector
end