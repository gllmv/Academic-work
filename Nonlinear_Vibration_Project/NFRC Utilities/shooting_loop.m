function [y_i, exit_flag] = shooting_loop(T, y_0p, odeOpts, fsOpts,F)
    residual_fct = @(y) residual_shoot(T,y,odeOpts,F);
    
    [y_i,~,exit_flag] = fsolve(residual_fct, y_0p(:), fsOpts);  % ensure column

    if exit_flag <= 0
        warning('No convergence at f = %g', 1/T);
    end    
end