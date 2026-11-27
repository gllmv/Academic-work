function [f , max_amp, min_amp,avg_amp,y0_sol] = NNM(Omega_list,y0_guess) % Principal function

    odeOpts = odeset('RelTol',1e-8,'AbsTol',1e-8);
    fsOpts  = optimoptions('fsolve','Display','none','FunctionTolerance',1e-7,'StepTolerance',1e-8, 'MaxIterations', 200, 'MaxFunctionEvaluations', 400);

    % Initialize output variables
    T_list = 2*pi./Omega_list;
    f = Omega_list/(2*pi);
    
    nFreq  = numel(Omega_list);
    max_amp    = zeros(2,nFreq);     % response amplitude (max x)
    min_amp    = zeros(2,nFreq);     % response amplitude (min x)
    avg_amp    = zeros(2,nFreq);

    y0_sol = zeros(4,nFreq);     % periodic initial states

    %process for all frequencies
    for j = 1:nFreq
        % disp('Frequency:')
        % disp(f(j))
        
        T = T_list(j);
        
        [y0_p,warning] = shooting_loop_NNM(y0_guess, T, odeOpts, fsOpts);

        [~, Y] = ode45(@(t,x) fct_NNM(t, x), [0 T], y0_p, odeOpts);
        
        x1 = Y(:,1);
        x2 = Y(:,2);

        % Example measure: max displacement amplitude in one period
        if warning <=0
            max_amp(1,j) = NaN;
            max_amp(2,j) = NaN;
            min_amp(1,j) = NaN;
            min_amp(2,j) = NaN;
            avg_amp(1,j) = NaN;
            avg_amp(2,j) = NaN;
            y0_sol(:,j) = y0_p;
        else
            max_amp(1,j) = max((x1));
            max_amp(2,j) = max((x2));
            min_amp(1,j) = min((x1));
            min_amp(2,j) = min((x2));
            avg_amp(1,j) = (abs(max(x1)) +abs(min(x1)))/2;
            avg_amp(2,j) = (abs(max(x2)) +abs(min(x2)))/2;
            y0_sol(:,j) = y0_p;
        end

    
        % Use continuation: initial guess for next frequency = current solution
        y0_guess = y0_p;
    end
end