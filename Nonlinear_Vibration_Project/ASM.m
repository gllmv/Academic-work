function [x_1_0 , xdd_x , xd_1_0 , xdd_xd] = ASM(x,xd,xdd, f_min,f_max,dofs,tol_k,tol_c)

    % Inputs : 
    % x: displacement of interrest (put the difference if you want in between dof motion) 
    % xd: speed of interrest (put the difference if you want in between dof motion)
    % xdd : acceleration of interrest
    set(groot, 'defaultTextInterpreter','latex');
    set(groot, 'defaultAxesTickLabelInterpreter','latex');
    set(groot, 'defaultLegendInterpreter','latex');

    k = f_min-3;
    l = f_max-3;
    x_1_0 = [];
    xd_1_0 = [];
    xdd_x = [];
    xdd_xd = [];
    for i = (k)*60000: (l)*60000
        if abs(xd(i))<tol_k
            x_1_0 = [x_1_0 , x(i)];
            xdd_x = [xdd_x , xdd(i)];
        end
    end
    for i = (k)*60000: (l)*60000
        if abs(x(i))<tol_c
            xd_1_0 = [xd_1_0 , xd(i)];       
            xdd_xd = [xdd_xd , xdd(i)];
        end
    end
    
    figure;
    subplot(1, 2, 1);
    plot(x_1_0 , -xdd_x , 'DisplayName', 'Stiffness','LineStyle','none','Marker','.',Color =[0 0 0 0.8]);
    xlabel(dofs{1} ,'Interpreter', 'latex');
    ylabel(dofs{3} ,'Interpreter', 'latex');
    legend show;
    grid on;

    subplot(1, 2, 2);
    plot(xd_1_0 , -xdd_xd , 'DisplayName', 'Damping','LineStyle','none','Marker','.',Color =[0 0 0 0.8]);
    xlabel(dofs{2} ,'Interpreter', 'latex');
    ylabel(dofs{3} ,'Interpreter', 'latex');
    legend show;
    grid on;
end 