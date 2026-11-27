function [k_first_1,k_first_2,MSE] = display_RFS_DOT(n_esti,n_max, x,xd,xdd,pex ,M,K,C ,f_min,f_max)

    set(groot, 'defaultTextInterpreter','latex');
    set(groot, 'defaultAxesTickLabelInterpreter','latex');
    set(groot, 'defaultLegendInterpreter','latex');

    k_first_1 = zeros(n_esti, n_max- n_esti+ 1); % Preallocate for storing results
    k_first_2 = zeros(n_esti, n_max- n_esti+ 1); % Preallocate for storing results
    [k_first_1, k_first_2,MSE] = RFS_dot(x,xd,xdd,pex,M,K,C,n_esti,n_max,f_min,f_max);
    index_1 = [];
    index_2 = [];
    
    for i = n_esti:n_max
        index_1 = [index_1,i];
        index_2 = [index_2,i];
    end


    figure;
    subplot(1,2,1);
    for i = 1:size(k_first_1, 1)
        h = plot(index_1, k_first_1(i, :));hold on
        if 0<i && i<=size(k_first_1, 1)/3 && k_first_1(i,end) >= 1000
            text(index_1(1), 1000+k_first_1(i, 1),sprintf('$q_1^%d$', i), 'FontSize', 8,'Color',h.Color);
        elseif size(k_first_1, 1)/3<i && i<=2*size(k_first_1, 1)/3 &&k_first_1(i,end) >= 1000
            text(index_1(1), 1000+k_first_1(i, 1)-0.2,sprintf('$q_2^%d$', i-size(k_first_1, 1)/3), 'FontSize', 8,'Color',h.Color);
        elseif 2*size(k_first_1, 1)/3<i && i<=size(k_first_1, 1) && k_first_1(i,end) >= 1000
            text(index_1(1), 1000+k_first_1(i, 1)+0.2,sprintf('$(q_1-q_2)^%d$', i-2*size(k_first_1, 1)/3), 'FontSize', 8,'Color',h.Color);
        end
    end
    title('$Damping gains for q_1$');
    xlabel('Index');
    ylabel('$k_1 Values$');
    
    labez_legend = cell(1, size(k_first_1, 1));
    for j = 1:size(k_first_1, 1)/3
        labez_legend{j} = sprintf('$q_1^%d$', j);
    end
    for j = 1:size(k_first_1, 1)/3
        labez_legend{size(k_first_1, 1)/3+j} = sprintf('$q_2^%d$', j);
    end
    for j = 1:size(k_first_1, 1)/3
        labez_legend{2*size(k_first_1, 1)/3+j} = sprintf('$(q_1-q_2)^%d$', j);
    end
    legend(labez_legend);
    grid on;
    
    subplot(1,2,2);
    for i = 1:size(k_first_2, 1)
        h = plot(index_2, k_first_2(i, :));hold on
        if 0<i && i<=size(k_first_2, 1)/3 && k_first_2(i,end) >= 1000
            text(index_2(1), 1000+k_first_2(i, 1),sprintf('$q_1^%d$', i), 'FontSize', 8,'Color',h.Color);
        elseif size(k_first_2, 1)/3<i && i<=2*size(k_first_2, 1)/3 && k_first_2(i,end) >= 1000
            text(index_2(1), 1000+k_first_2(i, 1),sprintf('$q_2^%d$', i-size(k_first_2, 1)/3), 'FontSize', 8,'Color',h.Color);
        elseif 2*size(k_first_2, 1)/3<i && i<=size(k_first_2, 1) && k_first_2(i,end) >= 1000
            text(index_2(1), 1000+k_first_2(i, 1),sprintf('$(q_1-q_2)^%d$', i-2*size(k_first_2, 1)/3), 'FontSize', 8,'Color',h.Color);
        end
    end
    title('$Damping gains for q_2$');
    xlabel('Index');
    ylabel('$k_2 Values$');
    grid on;
    
end