function F = NNM_residual_freq(y0, Omega, odeOpts)

    T = 2*pi/Omega;

    % Integrate over one period
    [~,Y] = ode45(@(t,x) fct_NNM(t,x), [0 T], y0, odeOpts);

    yT = Y(end,:)';   % state at t = T

    periodic = yT - y0;     % 4x1

    % Phase condition: dq1(0) = 0
    phase = y0(3);

    % Build 4x1 residual: 3 periodic + 1 phase
    F = [periodic(1:3);
         phase];
end