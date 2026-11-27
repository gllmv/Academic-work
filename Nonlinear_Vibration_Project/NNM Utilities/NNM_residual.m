function h = NNM_residual(T,y_0p, odeOpts)

    % Integrate over one period
    [~,Y] = ode45(@(t,x) fct_NNM(t,x), [0 T], y_0p, odeOpts);
    yT = Y(end,:)';

    % Phase condition: dq1(0) = 0
    h = yT - y_0p(:);
    % phase = y0(3);
    % 
    % F = [h;phase];
end