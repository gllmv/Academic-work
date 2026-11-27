function h = residual_shoot( T, y_0p,odeOpts,F)
    [~,Y] = ode45(@(t,x) fct(t,x,T,F),[0,T],y_0p,odeOpts);
    yT = Y(end,:)';
    h = yT-y_0p(:);
end