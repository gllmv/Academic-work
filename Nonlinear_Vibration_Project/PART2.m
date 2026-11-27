% PART 2

clear; close all; clc;
addpath(fullfile(pwd,'Experimental Measurements'))


set(groot, 'defaultTextInterpreter','latex');
set(groot, 'defaultAxesTickLabelInterpreter','latex');
set(groot, 'defaultLegendInterpreter','latex');
set(0, 'DefaultFigureRenderer', 'opengl');
cyan_color = [0 1 1 0.1];
gray_color = [0.4 0.4 0.4]; 
blue_color  = [0 0 1 0.5];
green_color = [1 0 0 0.5];

M = [1 0; 
    0 1];
C = [3 -1;
    -1 3];
K = [2*10^4 -1*10^4;
    -1*10^4 2*10^4];

% Loading the data

tot_num_set = 3 ; % total number of test set
DATA = cell(3,tot_num_set);
for i = 1:tot_num_set % number of the test set
    for j = 1:3 % number of the test
    file_name = sprintf('group4_test%d_%d.mat',i,j);
    DATA{i,j} = load(file_name); % mettre les fichiers
    end
end

% Case 1 : Sine Sweep F = 500 N

[ext_force1,pex1,t1,x1,xd1,xdd1] = deal( DATA{1,1}.ext_force, DATA{1,1}.pex,DATA{1,1}.t,DATA{1,1}.x,DATA{1,1}.xd,DATA{1,1}.xdd);
freq1 = 3*ones([1,length(t1)]) + t1/60 ;

% Case 2 : Sine Sweep F = 500 N reverse

[ext_force2,pex2,t2,x2,xd2,xdd2] = deal( DATA{1,2}.ext_force, DATA{1,2}.pex,DATA{1,2}.t,DATA{1,2}.x,DATA{1,2}.xd,DATA{1,2}.xdd );
freq2 = 60*ones([1,length(t2)]) - t2/60;

% Case 3 : Sine Sweep F = 50 N reverse (Force 1st deree of freedom)
[ext_force3,pex3,t3,x3,xd3,xdd3] = deal( DATA{1,3}.ext_force, DATA{1,3}.pex,DATA{1,3}.t,DATA{1,3}.x,DATA{1,3}.xd,DATA{1,3}.xdd );
freq3 = 60*ones([1,length(t3)]) - t3/60;

% Case 4 : Sine Sweep F = 50 
[ext_force4,pex4,t4,x4,xd4,xdd4] = deal( DATA{2,1}.ext_force, DATA{2,1}.pex,DATA{2,1}.t,DATA{2,1}.x,DATA{2,1}.xd,DATA{2,1}.xdd );
freq4 = t4/60 + 3*ones([1,length(t4)]);

% Case 5 : Sine Sweep F = 50 2nd dof
[ext_force5,pex5,t5,x5,xd5,xdd5] = deal( DATA{2,2}.ext_force, DATA{2,2}.pex,DATA{2,2}.t,DATA{2,2}.x,DATA{2,2}.xd,DATA{2,2}.xdd );
freq5 = t5/60 + 3*ones([1,length(t5)]);

% Case 6 : Sine Sweep F = 25 
[ext_force6,pex6,t6,x6,xd6,xdd6] = deal( DATA{2,3}.ext_force, DATA{2,3}.pex,DATA{2,3}.t,DATA{2,3}.x,DATA{2,3}.xd,DATA{2,3}.xdd );
freq6 = 3*ones([1,length(t6)]) + t6/60;

% Case 7 : Sine Sweep F = 150 
[ext_force7,pex7,t7,x7,xd7,xdd7] = deal( DATA{3,1}.ext_force, DATA{3,1}.pex,DATA{3,1}.t,DATA{3,1}.x,DATA{3,1}.xd,DATA{3,1}.xdd );
freq7 = t7/60 + 3*ones([1,length(t7)]);

% Case 8 : Sine Sweep F = 150 reverse
[ext_force8,pex8,t8,x8,xd8,xdd8] = deal( DATA{3,2}.ext_force, DATA{3,2}.pex,DATA{3,2}.t,DATA{3,2}.x,DATA{3,2}.xd,DATA{3,2}.xdd );
freq8 = -t8/60 + 60*ones([1,length(t8)]);

% Case 9 : Sine Sweep F = 150 2nd dof 
[ext_force9,pex9,t9,x9,xd9,xdd9] = deal( DATA{3,3}.ext_force, DATA{3,3}.pex,DATA{3,3}.t,DATA{3,3}.x,DATA{3,3}.xd,DATA{3,3}.xdd );
freq9 = 3*ones([1,length(t9)]) + t9/60;


disp('///// Part 2 /////');
%Plot the external forces for each case

figure;
plot(freq4, x4(1,:),'DisplayName','Normal 50N');hold on
plot(freq3, x3(1,:),'DisplayName','Reverse 50N');hold off
%title('External Force Case 3/4: 50 N');
xlabel('Frequency [Hz]');
ylabel('Displacement $q_1$ [m]');
legend show 
grid on;

figure;
plot(freq7, x7(1,:),'DisplayName','Normal 150N');hold on
plot(freq8, x8(1,:),'DisplayName','Reverse 150N');hold off
%title('External Force Case 3/4: 50 N');
xlabel('Frequency [Hz]');
ylabel('Displacement $q_1$ [m]');
legend show 
grid on;

figure;
plot(freq1, x1(1,:),'DisplayName','500N');hold on
plot(freq7, x7(1,:),'DisplayName','150N');hold off;hold on
plot(freq4, x4(1,:),'DisplayName','50N');hold off;hold on
plot(freq6, x6(1,:),'DisplayName','25N');hold off
%title('External Force Case 5/6: 25 N');
xlabel('Frequency [Hz]');
ylabel('Displacement $q_1$ [m]');
legend show 
grid on;


%%%%%% Plot the ASM for F = 50N %%%%%%%
disp('///// ASM /////');

% q_1
dofs = {'$q_1\ [m]$';'$\dot{q_1}\ [m/s]$';'$- \ddot{q}_1\ [\mathrm{m/s^2}]$'};
[x5_1_0   , xdd5_x5 , xd5_1_0 , xdd5_xd5] = ASM(x5(1,:),xd5(1,:),xdd5(1,:), 14.5, 18,dofs,0.01,0.0001);


% q_2 - q_1
dofs = {'$q_2 - q_1\ [m]$';'$\dot{q_2} - \dot{q_1}\ [m/s]$';'$- \ddot{q}_2\ [\mathrm{m/s^2}]$'};
[x4_1_0   , xdd4_x4 , xd4_1_0 , xdd4_xd4] = ASM(x4(2,:)-x4(1,:),xd4(2,:)-xd4(1,:),xdd4(2,:), 23, 27.5,dofs,0.01,0.00002);


% q_2
dofs = {'$q_2\ [m]$';'$\dot{q_2}\ [m/s]$';'$- \ddot{q}_2\ [\mathrm{m/s^2}]$'};
[x4_1_0   , xdd4_x4 , xd4_1_0 , xdd4_xd4] = ASM(x4(2,:),xd4(2,:),xdd4(2,:), 24, 27.5,dofs,0.01,0.00004);




% Plot the external forces for each case (7/9): Sinsweep of 150N
% Plot the ASM for 50N

% q_1
dofs = {'$q_1\ [m]$';'$\dot{q_1}\ [m/s]$';'$- \ddot{q}_1\ [\mathrm{m/s^2}]$'};
[x9_1_0   , xdd9_x9 , xd9_1_0 , xdd9_xd9] = ASM(x9(1,:),xd9(1,:),xdd9(1,:), 16, 19,dofs,0.005,0.0001);


% q_2 - q_1
dofs = {'$q_2 - q_1\ [m]$';'$\dot{q_2} - \dot{q_1}\ [m/s]$';'$- \ddot{q}_2\ [\mathrm{m/s^2}]$'};
[x7_1_0   , xdd7_x7 , xd7_1_0 , xdd7_xd7] = ASM(x7(2,:)-x7(1,:),xd7(2,:)-xd7(1,:),xdd7(2,:), 23, 31.2,dofs,0.01,0.00005);


% q_2
dofs = {'$q_2\ [m]$';'$\dot{q_2}\ [m/s]$';'$- \ddot{q}_2\ [\mathrm{m/s^2}]$'};
[x7_1_0   , xdd7_x7 , xd7_1_0 , xdd7_xd7] = ASM(x7(2,:),xd7(2,:),xdd7(2,:), 23, 31.2,dofs,0.01,0.0001);

% 
%%%%%% RFS %%%%%%%

disp('///// RFS /////');

% First dof exited  
n_esti = 5;
n_max = 10;
[~,~,MSE] = display_RFS(n_esti,n_max, x4,xd4,xdd4,pex4 ,M,K,C ,14,19);
fprintf('MSEs stiffness between 14 and 19 Hz: %d \n',MSE);
[~,~,MSE] = display_RFS(n_esti,n_max, x4,xd4,xdd4,pex4 ,M,K,C ,23,27.5);
fprintf('MSEs stiffness between 23 and 27 Hz: %d \n',MSE);

n_esti = 5;
n_max = 15;
[~,~,MSE] = display_RFS_DOT(n_esti,n_max, x4,xd4,xdd4,pex4 ,M,K,C ,14,19);
fprintf('MSEs damping between 14 and 19 Hz: %d \n',MSE);
[~,~,MSE] = display_RFS_DOT(n_esti,n_max, x4,xd4,xdd4,pex4 ,M,K,C ,23,27.5);
fprintf('MSEs damping between 23 and 27 Hz: %d \n',MSE);

% Second Dof dof exited

n_esti = 5;
n_max = 10;
[~,~,MSE] = display_RFS(n_esti,n_max, x5,xd5,xdd5,pex5 ,M,K,C ,14,19);
fprintf('MSEs stiffness between 14 and 19 Hz: %d \n',MSE);
[~,~,MSE] = display_RFS(n_esti,n_max, x5,xd5,xdd5,pex5 ,M,K,C ,23,28);
fprintf('MSEs stiffness between 23 and 27 Hz: %d \n',MSE);

n_esti = 5;
n_max = 15;
[~,~,MSE] = display_RFS_DOT(n_esti,n_max, x5,xd5,xdd5,pex5 ,M,K,C ,14,19);
fprintf('MSEs damping between 14 and 19 Hz: %d \n',MSE);
[~,~,MSE] = display_RFS_DOT(n_esti,n_max, x5,xd5,xdd5,pex5 ,M,K,C ,23,28);
fprintf('MSEs damping between 23 and 27 Hz: %d \n',MSE);
