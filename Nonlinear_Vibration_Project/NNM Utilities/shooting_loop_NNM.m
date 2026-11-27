function [y_i, exit_flag] = shooting_loop_NNM(y_0p, T, odeOpts, fsOpts)
    residual_fct = @(y) NNM_residual(T,y,odeOpts);
    
    [y_i,~,exit_flag] = fsolve(residual_fct, y_0p(:), fsOpts);  % ensure column

    if exit_flag <= 0
        warning('No convergence at f = %g', 1/T);
    end    
end