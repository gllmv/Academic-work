function [z_corr, info] = corrector_MP(z_pred, z_ref, t, ds, odeOpts,F)
    z   = z_pred;
    tol = 1e-8;
    maxIt = 20;

    for it = 1:maxIt
        F_true = residual_augmented(z, z_ref, t, ds, odeOpts,F);
        if norm(F_true) < tol
            info.converged = true;
            info.iter = it;
            z_corr = z;
            return;
        end

        J  = jacobian_F(z, z_ref, t, ds, odeOpts,F);
        dz = - pinv(J) * F_true;   % Moore–Penrose step

        z = z + dz;
    end

    info.converged = false;
    info.iter = maxIt;
    z_corr = z;
end

function J = jacobian_F(z, z_ref, t, ds, odeOpts,F)
    F0 = residual_augmented(z, z_ref, t, ds, odeOpts,F);
    n  = numel(z);
    J  = zeros(numel(F0), n);
    epsFD = 1e-6;

    for i = 1:n
        dz      = zeros(n,1);
        dz(i)   = epsFD;
        F_plus  = residual_augmented(z + dz, z_ref, t, ds, odeOpts,F);
        J(:,i)  = (F_plus - F0)/epsFD;
    end
end