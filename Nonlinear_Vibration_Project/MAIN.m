% Code written by Guillaume V., edited in 2025

% Note : this main code can take several minutes to run
% To execute parts separately (ASM, NFRC / NNM) run PART2 and PART3
% respectively

addpath(fullfile(pwd,'Experimental Measurements'))
addpath(fullfile(pwd,'NFRC Utilities'))
addpath(fullfile(pwd,'NNM Utilities'))
addpath(fullfile(pwd,'RFS Utilities'))


clear; close all; clc;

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


% State space matrix
A = [zeros(2) eye(2);-K/M -C/M];
B = [zeros(2, 2); eye(2)/M];
C_out = [eye(2) zeros(2)];
D = zeros(2, 2);



%Part 0 : linear system

x0 = zeros(4, 1);
% Create the state-space system
sys = ss(A, B, C_out, D);
% Calculate the eigenfrequencies of the system

[eigenmode, eigenvalues] = eig(A);
eigenfrequencies = sqrt(real(eigenvalues).^2 + imag(eigenvalues).^2)/(2*pi);
disp('Linear resonnances')
disp(eigenfrequencies(1,1));
disp(eigenfrequencies(3,3));
% Plot the Bode plot of the state-space system
figure;
bode(sys);
grid on;
% Define the frequency range for the sine sweep
f_start = 5; % Starting frequency in Hz
f_end = 100; % Ending frequency in Hz
rate = 1; % Rate of frequency sweep in Hz/min
t_sweep = (f_end - f_start) / rate * 60; % Total time for the sweep in seconds
mag = 500; % magnitude of the input signal

% Time vector for the simulation 
t = linspace(0, t_sweep, 2*t_sweep*f_end); 

% Generate the sine sweep input on dof 1
u = [mag*sin(2 * pi * ((f_start + (f_end - f_start) * (t / t_sweep) / 2) .* t));zeros(1,length(t))];

% Simulate the system response
[y, t_out, ~] = lsim(sys, u, t);
f_out = f_start + (f_end - f_start) * (t_out / t_sweep);
% Plot the displacement response of the first degree of freedom
figure;
plot(f_out, y(:, 1));
title('Displacement Response of the First Degree of Freedom');
xlabel('Frequency (Hz)');
ylabel('Displacement');
grid on;

% Plot the displacement response of the second degree of freedom
figure;
plot(f_out, y(:, 2));
title('Displacement Response of the Second Degree of Freedom');
xlabel('Frequency (Hz)');
ylabel('Displacement');
grid on;


% Generate the sine sweep input on dof 2
u = [zeros(1,length(t));mag*sin(2 * pi * ((f_start + (f_end - f_start) * (t / t_sweep) / 2) .* t))];

% Simulate the system response
[y, t_out, x] = lsim(sys, u, t);
f_out = f_start + (f_end - f_start) * (t / t_sweep);
% Plot the displacement response of the first degree of freedom
figure;
plot(f_out, y(:, 1));
title('Displacement Response of the First Degree of Freedom');
xlabel('Frequency (Hz)');
ylabel('Displacement');
grid on;

% Plot the displacement response of the second degree of freedom
figure;
plot(f_out, y(:, 2));
title('Displacement Response of the Second Degree of Freedom');
xlabel('Frequency (Hz)');
ylabel('Displacement');
grid on;

% Display the result for the simulations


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


disp('///// Part 1 /////');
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

%stiffness values

% K*q1^5 = 2.7e5
% K*q2^2 = 1.8e5
% K*q2^3 = 3.3e6


% Part 3

% 3.2 : Nonlinear Frequency Response Curves  
disp('///// NFRC /////');
% Sequential continuation for NFRC

NI2D_NFRC1_dof1 = load('Model_projet_NL_Frequency_Response_dof_1_50N1DOF.mat');
NI2D_NFRC1_dof2 = load('Model_projet_NL_Frequency_Response_dof_2_50N1DOF.mat');

Omega_list = linspace(2*pi*3,2*pi*60,6*(60-3)+1);
F=[50;0];
[Omegas1, max_amp1, min_amp1, avg_amp1, y0_sol1] = NFRC(Omega_list,F);
Omega_list = linspace(2*pi*60,2*pi*3,6*(60-3)+1);
[Omegas2, max_amp2, min_amp2, avg_amp2, y0_sol2] = NFRC(Omega_list,F);
max_amp = [max_amp1,max_amp2];
min_amp = [min_amp1,min_amp2];
avg_amp = [avg_amp1,avg_amp2];
Omegas = [Omegas1,Omegas2];

figure;
subplot(2,1,1);
plot(freq4, x4(1,:),'DisplayName','Normal 50N 1st DOF');hold on
plot(freq3, x3(1,:),'DisplayName','Reversed 50N 2nd DOF');hold on
plot(Omegas,max_amp(1,:),'DisplayName','NFRC','Color',[0 0 0 1] );
plot(Omegas,min_amp(1,:),'HandleVisibility', 'off','Color',[0 0 0 1] );
%title('External Force : 50 N at first DOF');
%xlabel('Frequency (Hz)');
xlim([5 35]); 
ylabel('Amplitude $q_1$ [m]');
%legend show 
grid on;

subplot(2,1,2);
plot(freq4, x4(2,:),'DisplayName','Sine sweep response');hold on
plot(freq3, x3(2,:),'DisplayName','Reversed sine sweep response');hold on
plot(Omegas,max_amp(2,:),'DisplayName','NFRC','Color',[0 0 0 1] );
plot(Omegas,min_amp(2,:),'HandleVisibility', 'off','Color',[0 0 0 1] );
xlim([5 35]); 
%title('External Force : 50 N at first DOF');
xlabel('Frequency [Hz]');
ylabel('Amplitude $q_2$ [m]');
legend show 
grid on;


% Moore penrose corrector with secant predictor

F=[50;0];

[Z_all, max_amp1,avg_amp1,min_amp1] = NFRC_continuation(0.1, 4000, F);
f_NFRC1 = Z_all(5,:)./(2*pi);

figure;
subplot(2,1,1);
plot(freq4, x4(1,:),'DisplayName','Sinesweep response');hold on
plot(freq3, x3(1,:),'DisplayName','Reversed sine sweep response');hold on
plot(f_NFRC1,max_amp1(1,:),'DisplayName','NFRC Moore Penrose','Color',[0 0 0 1]);hold on
plot(f_NFRC1,min_amp1(1,:),'HandleVisibility', 'off','Color',[0 0 0 1]);
xlim([5 35]); 
%title('External Force : 50 N at first DOF');
ylabel('Amplitude $q_1$ [m]');
legend show 
grid on;

subplot(2,1,2);
plot(freq4, x4(2,:),'DisplayName','Sinesweep response');hold on
plot(freq3, x3(2,:),'DisplayName','Reversed sine sweep response');hold on
plot(f_NFRC1,max_amp1(2,:),'DisplayName','NFRC Moore Penrose','Color',[0 0 0 1]);hold on
plot(f_NFRC1,min_amp1(2,:),'HandleVisibility', 'off','Color',[0 0 0 1]);
xlim([5 35]); 
%title('External Force : 50 N at first DOF');
xlabel('Frequency [Hz]');
ylabel('Amplitude $q_2$ [m]');
legend show 
grid on;

% NI2D Comparison

figure;
subplot(2,1,1);
plot(f_NFRC1,avg_amp1(1,:),'DisplayName','NFRC Moore Penrose','Color',[0 0 0 1]);hold on
plot(Omegas,avg_amp(1,:),'DisplayName','NFRC','Color',[0 0 1 1] );hold on
plot(NI2D_NFRC1_dof1.x,NI2D_NFRC1_dof1.y,'DisplayName','NFRC NI2D',color = gray_color, LineStyle='-.');
%title('External Force : 50 N at first DOF');
xlim([5 35]); 
ylabel('Amplitude $q_1$ [m]');
legend show ;
grid on;
subplot(2,1,2);
plot(f_NFRC1,avg_amp1(2,:),'DisplayName','NFRC Moore Penrose','Color',[0 0 0 1]);hold on
plot(Omegas,avg_amp(2,:),'DisplayName','NFRC','Color',[0 0 1 1] );hold on
plot(NI2D_NFRC1_dof2.x,NI2D_NFRC1_dof2.y,'DisplayName','NFRC NI2D',color = gray_color, LineStyle='-.');
%title('External Force : 50 N at first DOF');
xlim([5 35]); 
xlabel('Frequency [Hz]');
ylabel('Amplitude $q_2$ [m]');
legend show ;
grid on;

% 2nd DOF force

% Sequential continuation for NFRC

NI2D_NFRC2_dof1 = load('Model_projet_NL_Frequency_Response_dof_1_50N2DOF.mat');
NI2D_NFRC2_dof2 = load('Model_projet_NL_Frequency_Response_dof_2_50N2DOF.mat');

Omega_list = linspace(2*pi*3,2*pi*60,10*(60-3)+1);
F=[0;50];
[Omegas1, max_amp1_norm, min_amp1_norm, avg_amp1_norm, y0_sol1_norm] = NFRC(Omega_list,F);
Omega_list = linspace(2*pi*60,2*pi*3,10*(60-3)+1);
[Omegas2, max_amp2_norm, min_amp2_norm, avg_amp2_norm, y0_sol2_norm] = NFRC(Omega_list,F);
max_amp = [max_amp1_norm,max_amp2_norm];
min_amp = [min_amp1_norm,min_amp2_norm];
avg_amp = [avg_amp1_norm,avg_amp2_norm];
Omegas = [Omegas1,Omegas2];

figure;
plot(freq5, x5(1,:),'DisplayName','Sine sweep response');hold on
plot(Omegas,max_amp(1,:),'DisplayName','NFRC','Color',[0 0 0 1]);hold on
plot(Omegas,min_amp(1,:),'HandleVisibility', 'off','Color',[0 0 0 1]);
%title('External Force : 50 N at first DOF');
xlabel('Frequency [Hz]');
ylabel('Amplitude $q_1$ [m]');
legend show 
grid on;

figure;
plot(freq5, x5(2,:),'DisplayName','Sine sweep response');hold on
plot(Omegas,max_amp(2,:),'DisplayName','NFRC','Color',[0 0 0 1]);hold on
plot(Omegas,min_amp(2,:),'HandleVisibility', 'off','Color',[0 0 0 1]);
%title('External Force : 50 N at second DOF');
xlabel('Frequency [Hz]');
ylabel('Amplitude $q_2$ [m]');
legend show 
grid on;



% Moore penrose corrector with secant predictor

F=[0;50];

[Z_all, max_amp2,avg_amp2,min_amp2] = NFRC_continuation(0.1, 4000, F);
f_NFRC2 = Z_all(5,:)./(2*pi);

figure;
subplot(2,1,1);
plot(freq5, x5(1,:),'DisplayName','Sinesweep response');hold on
plot(f_NFRC2,max_amp2(1,:),'DisplayName','NFRC Moore Penrose','Color',[0 0 0 1]);hold on
plot(f_NFRC2,min_amp2(1,:),'HandleVisibility', 'off','Color',[0 0 0 1]);
%title('External Force : 50 N at second DOF');
xlim([5 35]); 
ylabel('Amplitude $q_1$ (m)');
legend show 
grid on;

subplot(2,1,2);
plot(freq5, x5(2,:),'DisplayName','Sinesweep response');hold on
plot(f_NFRC2,max_amp2(2,:),'DisplayName','NFRC Moore Penrose','Color',[0 0 0 1]);hold on
plot(f_NFRC2,min_amp2(2,:),'HandleVisibility', 'off','Color',[0 0 0 1]);
%title('External Force : 50 N at second DOF');
xlim([5 35]);  
xlabel('Frequency (Hz)');
ylabel('Amplitude $q_2$ (m)');
legend show 
grid on;

% NI2D Comparison

figure;
subplot(2,1,1);
plot(f_NFRC2,avg_amp2(1,:),'DisplayName','NFRC Moore penrose','Color',[0 0 0 1]);hold on
plot(Omegas,avg_amp(1,:),'DisplayName','NFRC','Color',[0 0 1 1]);hold on
plot(NI2D_NFRC2_dof1.x,NI2D_NFRC2_dof1.y,'DisplayName','NFRC NI2D',color = gray_color, LineStyle='-.');
%title('External Force : 50 N at second DOF');
xlim([5 35]);  
ylabel('Amplitude $q_1$ (m)');
legend show ;
grid on;

subplot(2,1,2);
plot(f_NFRC2,avg_amp2(2,:),'DisplayName','NFRC Moore Penrose','Color',[0 0 0 1]);hold on
plot(Omegas,avg_amp(2,:),'DisplayName','NFRC','Color',[0 0 1 1]);hold on
plot(NI2D_NFRC2_dof2.x,NI2D_NFRC2_dof2.y,'DisplayName','NFRC NI2D',color = gray_color, LineStyle='-.');
%title('External Force : 50 N at second DOF');
xlim([5 35]); 
xlabel('Frequency [Hz]');
ylabel('Amplitude $q_2$ [m]');
legend show ;
grid on;


% NNM

% Superposition on the NFRC
disp('///// NNM /////');


freq_range = 2*pi*linspace(15.92, 19.28, 500);
y0_first = [0.002, 0.002, 0, 0];
[f_NNM , max_amp_NNM, min_amp_NNM, avg_amp_NNM, y0_sol_NNM] = NNM(freq_range, y0_first);
freq_range = 2*pi*linspace(27.567, 28, 500);
y0_first = [0.005, 0.005, 0, 0];
[f_NNM2 , max_amp_NNM2, min_amp_NNM2,avg_amp_NNM2,y0_sol_NNM2] = NNM(freq_range,y0_first);

figure;
subplot(2,1,1);
plot([15.9155, f_NNM], [0, max_amp_NNM(1,:)],'DisplayName', 'NNM', Linestyle='-', Marker='None',Color =[0 0 0 1]); hold on
plot([27.566, f_NNM2], [0, max_amp_NNM2(1,:)],'HandleVisibility', 'off', Linestyle='-', Marker='None',Color =[0 0 0 1]); hold on
plot(f_NFRC1, max_amp1(1,:),  'DisplayName', 'NFRC $1^{st}$ dof exited',Color = [0 0 0 1], Linestyle=':');
plot(f_NFRC2, max_amp2(1,:),  'DisplayName', 'NFRC $2^{nd}$ dof exited',Color = [0 0 0 1], Linestyle='--');
xlim([5 35]); 
%xlabel('Frequency  (excitation in Hz)');
ylabel('Backbone response $q_1$ [m]');
%title('NNM ($q_1$)');
legend show;
grid on;
subplot(2,1,2);
plot([15.9155, f_NNM], [0, max_amp_NNM(2,:)],'DisplayName', 'NNM', Linestyle='-', Marker='None',Color =[0 0 0 1]); hold on
plot([27.566, f_NNM2], [0, max_amp_NNM2(2,:)], 'HandleVisibility', 'off',Linestyle='-', Marker='None',Color =[0 0 0 1]); hold on
plot(f_NFRC1, max_amp1(2,:), 'DisplayName', 'NFRC $1^{st}$ dof exited',Color = [0 0 0 1], Linestyle=':');
plot(f_NFRC2, max_amp2(2,:), 'DisplayName', 'NFRC $2^{nd}$ dof exited',Color = [0 0 0 1], Linestyle='--');
xlim([5 35]); 
xlabel('Frequency [Hz]');
ylabel('Backbone response $q_2$ [m]');
%title('NNM ($q_2$)');
%legend show;
grid on;



% Comparison with NI2D data
NI2D_16_dof1 = load('Model_projet_Amplitude_vs_frequency_plot_dof_1_f16hz.mat');
NI2D_16_dof2 = load('Model_projet_Amplitude_vs_frequency_plot_dof_2_frec_16Hz.mat');

figure;
subplot(2,1,1);
plot([15.9155, f_NNM], [0, -min_amp_NNM(1,:)], ...
    'DisplayName', 'Simulated NNM', Linestyle='-', Marker='None',Color =[0 0 0 1]); hold on
plot(NI2D_16_dof1.x, NI2D_16_dof1.y, 'Color', gray_color, ...
    'DisplayName', 'NI2D', LineStyle='-.'); hold on
%xlabel('Frequency  (excitation in Hz)');
ylabel('Backbone response $q_1$ [m]');
%title('NNM around first resonance ($q_1$)');
legend show;
grid on;

subplot(2,1,2);
plot([15.9155, f_NNM], [0, -min_amp_NNM(2,:)], ...
    'DisplayName', 'Simulated NNM', Linestyle='-', Marker='None',Color =[0 0 0 1]); hold on
plot(NI2D_16_dof2.x, NI2D_16_dof2.y, 'Color', gray_color, ...
    'DisplayName', 'NI2D', LineStyle='-.'); hold on
xlabel('Frequency [Hz]');
ylabel('Backbone response $q_2$ [m]');
%title('NNM around first resonance ($q_1$)');
%legend show;
grid on;



NI2D_27_dof1 = load('Model_projet_Amplitude_vs_frequency_plot_dof_1_f27hz.mat');
NI2D_27_dof2 = load('Model_projet_Amplitude_vs_frequency_plot_dof_2_f27hz.mat');

figure;
subplot(2,1,1);
plot([27.566, f_NNM2], [0, -min_amp_NNM2(1,:)], ...
    'DisplayName', 'Simulated NNM', Linestyle='-', Marker='None',Color =[0 0 0 1]); hold on
plot(NI2D_27_dof1.x, NI2D_27_dof1.y, 'Color', gray_color, ...
    'DisplayName', 'NI2D', LineStyle='-.'); hold on
%xlabel('Frequency  (excitation in Hz)');
ylabel('Backbone response $q_1$ [m]');
%title('NNM around second resonance ($q_1$)');
legend show;
grid on;

subplot(2,1,2);
plot([27.566, f_NNM2], [0, -min_amp_NNM2(2,:)], ...
    'DisplayName', 'Simulated NNM', Linestyle='-', Marker='None',Color =[0 0 0 1]); hold on
plot(NI2D_27_dof2.x, NI2D_27_dof2.y, 'Color', gray_color, ...
    'DisplayName', 'NI2D', LineStyle='-.'); hold on
xlabel('Frequency [Hz]');
ylabel('Backbone response $q_2$ [m]');
%title('NNM around second resonance ($q_1$)');
%legend show;
grid on;