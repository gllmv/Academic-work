function [f, max_amp, min_amp, avg_amp, y0_sol] = NFRC(Omega_list,F) % Principal function

    odeOpts = odeset('RelTol',1e-7,'AbsTol',1e-8);
    fsOpts  = optimoptions('fsolve','Display','none','FunctionTolerance',1e-10,'StepTolerance',1e-10, 'MaxIterations', 100, 'MaxFunctionEvaluations', 50);

    % Initialize output variables
    T_list = 2*pi./Omega_list;
    f = Omega_list/(2*pi);
    
    nFreq  = numel(Omega_list);
    max_amp   = zeros(2,nFreq);     % response amplitude (max |x|)
    min_amp   = zeros(2,nFreq);
    avg_amp   = zeros(2,nFreq);
    y0_sol = zeros(4,nFreq);     % periodic initial states

    y0_guess = zeros(4,1);

    %process for all frequencies
    for j = 1:nFreq
        %disp('Frequency:')
        %disp(f(j))

        T = T_list(j);
        
        [y0_p,warning] = shooting_loop(T, y0_guess, odeOpts, fsOpts,F);

        [~, Y] = ode45(@(t,x) fct(t, x, T,F), [0 T], y0_p, odeOpts);
        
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
            y0_sol(:,j) = 0.002;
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






%Reverse
% Omega_list = linspace(2*pi*60,2*pi*3,2*(60-3)+1);
% [Omegas,amp] = NFRC_fct(Omega_list);
% 
% figure;
% plot(Omegas, amp,'-o');
% xlabel('\Omega  (excitation frequency)');
% ylabel('Periodic response amplitude  max|x(t)|');
% title('Nonlinear Frequency Response Curve via Shooting + fsolve');
% grid on;



%Todo list to have a proper working algorithm

% 1 Do the regular shooting predictive algorithm
    % 1.0 Define properly the system for NFRC   done
    % 1.1 make the residual function            done (base on runge-kutta,important to mention)
    % 1.2 Define the shooting loop              done
    % 1.3 Define global shooting process NFRC   done (wrong prediction but
    % to chexk after)

% 2 Do the continuity algorithm
    % 2.1 Make the predictive step
    % 2.2 Make the corrector
    % 2.3Implement the detection to use continuity in the shooting algorithm