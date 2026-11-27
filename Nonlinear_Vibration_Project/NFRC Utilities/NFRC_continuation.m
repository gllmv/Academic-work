function [Z_all, max_amp, avg_amp, min_amp] = NFRC_continuation( ds, nSteps,F) %function implementing tangent continuation + Moore Penrose
    
    odeOpts = odeset('RelTol',1e-8,'AbsTol',1e-8);
    fsOpts  = optimoptions('fsolve','Display','none','FunctionTolerance',1e-8,'StepTolerance',1e-8);

    Z_all = zeros(5, nSteps);
    max_amp   = zeros(2, nSteps);
    avg_amp   = zeros(2, nSteps);
    min_amp   = zeros(2, nSteps);

    omega = 2*pi* 3; %begin at 3 hz with stadard continuation algorithm
    T   = 1/3;
    y0_guess = zeros(4,1);
    
    y0_p = shooting_loop(T, y0_guess, odeOpts, fsOpts,F);
    [~, Y] = ode45(@(t,x) fct(t, x, T, F), [0 T], y0_p, odeOpts);
    x1 = Y(:,1);
    x2 = Y(:,2);
    max_amp(1,1) = max(x1); avg_amp(1,1) = (abs(max(x1))+abs(min(x1)))/2; min_amp(1,1) = min(x1);
    max_amp(2,1) = max(x2); avg_amp(2,1) = (abs(max(x2))+abs(min(x2)))/2; min_amp(2,1) = min(x2);
    

    Z_all(:,1) = [y0_p;omega];   % after convergence
    disp(Z_all(5,1));

    % Step 1: get a second point by slightly changing Omega & re-solving (plain fsolve)
    % This gives you Z_all(:,2). Details omitted for brevity.
    omega = 2*pi* 3.5; %begin at 3 hz

    T   = 2*pi/omega;
    y0_guess = y0_p;
    
    y0_p = shooting_loop(T, y0_guess, odeOpts, fsOpts, F);
    [~, Y] = ode45(@(t,x) fct(t, x, T, F), [0 T], y0_p, odeOpts);
    x1 = Y(:,1);
    x2 = Y(:,2);
    max_amp(1,2) = max(x1); avg_amp(1,2) = (abs(max(x1))+abs(min(x1)))/2; min_amp(1,2) = min(x1);
    max_amp(2,2) = max(x2); avg_amp(2,2) = (abs(max(x2))+abs(min(x2)))/2; min_amp(2,2) = min(x2);

    
    Z_all(:,2) = [y0_p;omega];

    % From step 2 onward: pseudo–arclength continuation
    for k = 3:nSteps
        % Tangent (discrete) at previous point
        z_km1 = Z_all(:,k-1);
        z_km2 = Z_all(:,k-2);
        t = z_km1 - z_km2;
        t = t / norm(t);

        % Predictor
        z_pred = z_km1 + ds * t;

        % Corrector with Moore–Penrose
        [z_corr, info] = corrector_MP(z_pred, z_km1, t, ds, odeOpts,F);

        if ~info.converged
            warning('Continuation failed at step %d', k);
            break;
        end

        Z_all(:,k) = z_corr;

        % Compute amplitude at this (y0, Omega)
        y0    = z_corr(1:4);
        Omega = z_corr(5);
        T     = 2*pi/Omega;
        disp(k)
        [~, Y] = ode45(@(t,x) fct(t,x,T,F), [0 T], y0, odeOpts);
        x1 = Y(:,1);
        x2 = Y(:,2);
        max_amp(1,k) = max(x1); avg_amp(1,k) = (abs(max(x1))+abs(min(x1)))/2; min_amp(1,k) = min(x1);
        max_amp(2,k) = max(x2); avg_amp(2,k) = (abs(max(x2))+abs(min(x2)))/2; min_amp(2,k) = min(x2);
    end
end

