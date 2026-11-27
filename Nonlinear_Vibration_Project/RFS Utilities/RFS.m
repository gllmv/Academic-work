function [k_first_1,k_first_2,MSE] = RFS(x,dx,ddx,f_ext,M,K,C, N_poly_estimated,N_order_max,f_min,f_max)
    % Inputs
    % x : position vector 
    % xd : speed vector
    % xdd : acceleration vector
    % M : mass matrix
    % C : damping matrix
    % K : stiffness matrix
    % N_poly_estimated : maximal polynomial degree you want to display
    % N_order_max : maximum order for convergence
    % f_min, f_max : range of frequency studied in the signal

    % Check if input dimensions are consistent
    if size(x, 1) ~= 2
        error('Input x must have 2 rows corresponding to the two states.');
    end
    if size(dx, 1) ~= 2 || size(dx, 2) ~= size(x, 2)
        error('Input dx must have 2 rows and the same number of columns as x.');
    end
    if size(ddx, 1) ~= 2 || size(ddx, 2) ~= size(x, 2)
        error('Input dd must have 2 rows and the same number of columns as x.');
    end
    if size(M, 1) ~= 2 || size(M, 2) ~= 2
        error('Input M must be a 2x2 matrix.');
    end
    if size(C, 1) ~= 2 || size(C, 2) ~= 2
        error('Input C must be a 2x2 matrix.');
    end
    if size(K, 1) ~= 2 || size(K, 2) ~= 2
        error('Input K must be a 2x2 matrix.');
    end
    if N_poly_estimated < 1 || N_poly_estimated > N_order_max
        error('N_poly_estimated must be between 1 and N_order_max.');
    end
    if f_min >= f_max
        error('f_min must be less than f_max.');
    end


    i_tmin = (f_min -3)*60000+1;
    i_tmax = (f_max -3)*60000+1;
    b = zeros(i_tmax-i_tmin+1,2);
    for i = i_tmin:i_tmax
        bint = f_ext(:,i)-(M * ddx(:,i) + C*dx(:,i) + K*x(:,i));
        b(i-i_tmin+1,:) = bint.';
    end
    %nK = N_order_max - N_poly_estimated + 1;
    k_first_1 = zeros(3*N_poly_estimated,(N_order_max-N_poly_estimated+1));
    k_first_2 = zeros(3*N_poly_estimated,(N_order_max-N_poly_estimated+1));

    MSE = zeros(1, 2);    % column 1: DOF 1, column 2: DOF 2
    for k = N_poly_estimated : N_order_max
        fprintf('Order of polynomial : %d\n',k);
        A = zeros(i_tmax-i_tmin+1,3*k);
        for i = i_tmin:i_tmax
            %disp(3*i);
            for j = 1 : k
                A(i-i_tmin+1,j) = (x(1,i))^j;
            end
            for j = k+1:2*k
                A(i-i_tmin+1,j) = (x(2,i))^(j-k);
            end
            for j = 2*k+1:3*k
                A(i-i_tmin+1,j) = (x(2,i)-x(1,i))^(j-2*k);
            end
        end
        %disp('1 ok');
        A_dag = pinv(A);
        %disp('2 ok');
        k_list = A_dag * b;
        %disp(length(k_list));
        
        b_hat = A * k_list;           
        e = b - b_hat;                              
        sigma2 = var(b);              % variance of measured input (per DOF)
        MSE = 100 * mean(e.^2) ./ sigma2;   % 1x2 vector, DOF 1 and 2    

        rows = [1:N_poly_estimated, k+1:k+N_poly_estimated, 2*k+1 : 2*k+N_poly_estimated];
        k_first_1(1:3*N_poly_estimated,k-N_poly_estimated+1) = k_list(rows,1);
        k_first_2(1:3*N_poly_estimated,k-N_poly_estimated+1) = k_list(rows,2);
    end
end