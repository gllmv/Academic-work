function F_vect = residual_augmented(z, z_ref, t, ds, odeOpts,F)
    % z = [y0; Omega]
    y0    = z(1:4);
    Omega = z(5);
    T     = 2*pi/Omega;

    % 4x1 periodic residual via shooting
    h = residual_shoot(T, y0, odeOpts,F);   % same as before but using T

    % pseudo–arclength condition (scalar)
    psi = t.'*(z - z_ref) - ds;          % psi is the temporal residual

    F_vect = [h; psi];                        % define a new vector to solve for w as well
end