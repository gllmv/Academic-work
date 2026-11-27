% PART 3

clear; close all; clc;

addpath(fullfile(pwd,'Experimental Measurements'))
addpath(fullfile(pwd,'NFRC Utilities'))
addpath(fullfile(pwd,'NNM Utilities'))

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


% Part 3

% 3.2 : Nonlinear Frequency Response Curves  
disp('///// NFRC /////');
% Sequential continuation for NFRC

NI2D_NFRC1_dof1 = load('Model_projet_NL_Frequency_Response_dof_1_50N1DOF.mat');
NI2D_NFRC1_dof2 = load('Model_projet_NL_Frequency_Response_dof_2_50N1DOF.mat');

Omega_list = linspace(2*pi*3,2*pi*60,10*(60-3)+1);
F=[150;0];
[Omegas1, max_amp1, min_amp1, avg_amp1, y0_sol1] = NFRC(Omega_list,F);
Omega_list = linspace(2*pi*60,2*pi*3,10*(60-3)+1);
[Omegas2, max_amp2, min_amp2, avg_amp2, y0_sol2] = NFRC(Omega_list,F);
max_amp = [max_amp1,max_amp2];
min_amp = [min_amp1,min_amp2];
avg_amp = [avg_amp1,avg_amp2];
Omegas = [Omegas1,Omegas2];

figure;
subplot(2,1,1);
plot(freq7, x7(1,:),'DisplayName','Sine sweep response');hold on
plot(freq8, x8(1,:),'DisplayName','Reversed sine sweep response');hold on
plot(Omegas,max_amp(1,:),'DisplayName','NFRC','Color',[0 0 0 1] );
plot(Omegas,min_amp(1,:),'HandleVisibility', 'off','Color',[0 0 0 1] );
%title('External Force : 50 N at first DOF');
%xlabel('Frequency (Hz)');
xlim([5 35]); 
ylabel('Amplitude $q_1$ [m]');
%legend show 
grid on;

subplot(2,1,2);
plot(freq7, x7(2,:),'DisplayName','Sine sweep response');hold on
plot(freq8, x8(2,:),'DisplayName','Reversed sine sweep response');hold on
plot(Omegas,max_amp(2,:),'DisplayName','NFRC','Color',[0 0 0 1] );
plot(Omegas,min_amp(2,:),'HandleVisibility', 'off','Color',[0 0 0 1] );
xlim([5 35]); 
%title('External Force : 50 N at first DOF');
xlabel('Frequency [Hz]');
ylabel('Amplitude $q_2$ [m]');
legend show 
grid on;


% Moore penrose corrector with secant predictor
% 
% F=[150;0];
% 
% [Z_all, max_amp1,avg_amp1,min_amp1] = NFRC_continuation(0.01, 100000, F);
% f_NFRC1 = Z_all(5,:)./(2*pi);
% 
% figure;
% subplot(2,1,1);
% plot(freq7, x7(1,:),'DisplayName','Sinesweep response');hold on
% plot(freq8, x8(1,:),'DisplayName','Reversed sine sweep response');hold on
% plot(f_NFRC1,max_amp1(1,:),'DisplayName','NFRC Moore Penrose','Color',[0 0 0 1]);hold on
% plot(f_NFRC1,min_amp1(1,:),'HandleVisibility', 'off','Color',[0 0 0 1]);
% xlim([5 35]); 
% title('External Force : 150 N at first DOF');
% ylabel('Amplitude $q_1$ [m]');
% legend show 
% grid on;
% 
% subplot(2,1,2);
% plot(freq7, x7(2,:),'DisplayName','Sinesweep response');hold on
% plot(freq8, x8(2,:),'DisplayName','Reversed sine sweep response');hold on
% plot(f_NFRC1,max_amp1(2,:),'DisplayName','NFRC Moore Penrose','Color',[0 0 0 1]);hold on
% plot(f_NFRC1,min_amp1(2,:),'HandleVisibility', 'off','Color',[0 0 0 1]);
% xlim([5 35]); 
% %title('External Force : 150 N at first DOF');
% xlabel('Frequency [Hz]');
% ylabel('Amplitude $q_2$ [m]');
% legend show 
% grid on;

% % NI2D Comparison
% 
% figure;
% subplot(2,1,1);
% plot(f_NFRC1,avg_amp1(1,:),'DisplayName','NFRC Moore Penrose','Color',[0 0 0 1]);hold on
% plot(Omegas,avg_amp(1,:),'DisplayName','NFRC','Color',[0 0 1 1] );hold on
% plot(NI2D_NFRC1_dof1.x,NI2D_NFRC1_dof1.y,'DisplayName','NFRC NI2D',color = gray_color, LineStyle='-.');
% %title('External Force : 50 N at first DOF');
% xlim([5 60]); 
% ylabel('Amplitude $q_1$ [m]');
% legend show ;
% grid on;
% subplot(2,1,2);
% plot(f_NFRC1,avg_amp1(2,:),'DisplayName','NFRC Moore Penrose','Color',[0 0 0 1]);hold on
% plot(Omegas,avg_amp(2,:),'DisplayName','NFRC','Color',[0 0 1 1] );hold on
% plot(NI2D_NFRC1_dof2.x,NI2D_NFRC1_dof2.y,'DisplayName','NFRC NI2D',color = gray_color, LineStyle='-.');
% %title('External Force : 50 N at first DOF');
% xlim([5 60]); 
% xlabel('Frequency [Hz]');
% ylabel('Amplitude $q_2$ [m]');
% legend show ;
% grid on;
% 
% % 2nd DOF force
% 
% Sequential continuation for NFRC

NI2D_NFRC2_dof1 = load('Model_projet_NL_Frequency_Response_dof_Mass_1_500N.mat');
NI2D_NFRC2_dof2 = load('Model_projet_NL_Frequency_Response_dof_2_500N.mat');
% 
% Omega_list = linspace(2*pi*3,2*pi*60,10*(60-3)+1);
% F=[0;50];
% [Omegas1, max_amp1_norm, min_amp1_norm, avg_amp1_norm, y0_sol1_norm] = NFRC(Omega_list,F);
% Omega_list = linspace(2*pi*60,2*pi*3,10*(60-3)+1);
% [Omegas2, max_amp2_norm, min_amp2_norm, avg_amp2_norm, y0_sol2_norm] = NFRC(Omega_list,F);
% max_amp = [max_amp1_norm,max_amp2_norm];
% min_amp = [min_amp1_norm,min_amp2_norm];
% avg_amp = [avg_amp1_norm,avg_amp2_norm];
% Omegas = [Omegas1,Omegas2];
% 
% figure;
% plot(freq5, x5(1,:),'DisplayName','Sine sweep response');hold on
% plot(Omegas,max_amp(1,:),'DisplayName','NFRC','Color',[0 0 0 1]);hold on
% plot(Omegas,min_amp(1,:),'HandleVisibility', 'off','Color',[0 0 0 1]);
% %title('External Force : 50 N at first DOF');
% xlabel('Frequency [Hz]');
% ylabel('Amplitude $q_1$ [m]');
% legend show 
% grid on;
% 
% figure;
% plot(freq5, x5(2,:),'DisplayName','Sine sweep response');hold on
% plot(Omegas,max_amp(2,:),'DisplayName','NFRC','Color',[0 0 0 1]);hold on
% plot(Omegas,min_amp(2,:),'HandleVisibility', 'off','Color',[0 0 0 1]);
% %title('External Force : 50 N at second DOF');
% xlabel('Frequency [Hz]');
% ylabel('Amplitude $q_2$ [m]');
% legend show 
% grid on;
% 
% 
% 
% Moore penrose corrector with secant predictor

F=[500;0];

[Z_all, max_amp2,avg_amp2,min_amp2] = NFRC_continuation(0.01, 100000, F);
f_NFRC2 = Z_all(5,:)./(2*pi);

figure;
subplot(2,1,1);
plot(freq1, x1(1,:),'DisplayName','Sinesweep response');hold on
plot(freq2, x2(1,:),'DisplayName','Reversed Sinesweep response');hold on
plot(f_NFRC2,max_amp2(1,:),'DisplayName','NFRC Moore Penrose','Color',[0 0 0 1]);hold on
plot(f_NFRC2,min_amp2(1,:),'HandleVisibility', 'off','Color',[0 0 0 1]);
title('External Force : 500 N at first DOF');
xlim([5 35]); 
ylabel('Amplitude $q_1$ (m)');
legend show 
grid on;

subplot(2,1,2);
plot(freq1, x1(2,:),'DisplayName','Sinesweep response');hold on
plot(freq2, x2(2,:),'DisplayName','Reversed Sinesweep response');hold on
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
%plot(Omegas,avg_amp(1,:),'DisplayName','NFRC','Color',[0 0 1 1]);hold on
plot(NI2D_NFRC2_dof1.x,NI2D_NFRC2_dof1.y,'DisplayName','NFRC NI2D',color = gray_color, LineStyle='-.');
%title('External Force : 50 N at second DOF');
xlim([5 35]);  
ylabel('Amplitude $q_1$ (m)');
legend show ;
grid on;

subplot(2,1,2);
plot(f_NFRC2,avg_amp2(2,:),'DisplayName','NFRC Moore Penrose','Color',[0 0 0 1]);hold on
%plot(Omegas,avg_amp(2,:),'DisplayName','NFRC','Color',[0 0 1 1]);hold on
plot(NI2D_NFRC2_dof2.x,NI2D_NFRC2_dof2.y,'DisplayName','NFRC NI2D',color = gray_color, LineStyle='-.');
%title('External Force : 50 N at second DOF');
xlim([5 35]); 
xlabel('Frequency [Hz]');
ylabel('Amplitude $q_2$ [m]');
legend show ;
grid on;


% NNM

% Superposition on the NFRC
% disp('///// NNM /////');
% 
% 
% freq_range = 2*pi*linspace(15.92, 40, 5000);
% y0_first = [0.002, 0.002, 0, 0];
% [f_NNM , max_amp_NNM, min_amp_NNM, avg_amp_NNM, y0_sol_NNM] = NNM(freq_range, y0_first);
% freq_range = 2*pi*linspace(27.567, 37, 5000);
% y0_first = [0.005, 0.005, 0, 0];
% [f_NNM2 , max_amp_NNM2, min_amp_NNM2,avg_amp_NNM2,y0_sol_NNM2] = NNM(freq_range,y0_first);
% 
% figure;
% subplot(2,1,1);
% plot([15.9155, f_NNM], [0, max_amp_NNM(1,:)],'DisplayName', 'NNM', Linestyle='-', Marker='None',Color =[0 0 0 1]); hold on
% plot([27.566, f_NNM2], [0, max_amp_NNM2(1,:)],'HandleVisibility', 'off', Linestyle='-', Marker='None',Color =[0 0 0 1]); hold on
% plot(f_NFRC1, max_amp1(1,:),  'DisplayName', 'NFRC $1^{st}$ dof exited',Color = [0 0 0 1], Linestyle=':');
% plot(f_NFRC2, max_amp2(1,:),  'DisplayName', 'NFRC $2^{nd}$ dof exited',Color = [0 0 0 1], Linestyle='--');
% xlim([5 35]); 
% %xlabel('Frequency  (excitation in Hz)');
% ylabel('Backbone response $q_1$ [m]');
% %title('NNM ($q_1$)');
% legend show;
% grid on;
% subplot(2,1,2);
% plot([15.9155, f_NNM], [0, max_amp_NNM(2,:)],'DisplayName', 'NNM', Linestyle='-', Marker='None',Color =[0 0 0 1]); hold on
% plot([27.566, f_NNM2], [0, max_amp_NNM2(2,:)], 'HandleVisibility', 'off',Linestyle='-', Marker='None',Color =[0 0 0 1]); hold on
% plot(f_NFRC1, max_amp1(2,:), 'DisplayName', 'NFRC $1^{st}$ dof exited',Color = [0 0 0 1], Linestyle=':');
% plot(f_NFRC2, max_amp2(2,:), 'DisplayName', 'NFRC $2^{nd}$ dof exited',Color = [0 0 0 1], Linestyle='--');
% xlim([5 35]); 
% xlabel('Frequency [Hz]');
% ylabel('Backbone response $q_2$ [m]');
% %title('NNM ($q_2$)');
% %legend show;
% grid on;



% % Comparison with NI2D data
% NI2D_16_dof1 = load('Model_projet_Amplitude_vs_frequency_plot_dof_1_f16hz.mat');
% NI2D_16_dof2 = load('Model_projet_Amplitude_vs_frequency_plot_dof_2_frec_16Hz.mat');
% 
% figure;
% subplot(2,1,1);
% plot([15.9155, f_NNM], [0, -min_amp_NNM(1,:)], ...
%     'DisplayName', 'Simulated NNM', Linestyle='-', Marker='None',Color =[0 0 0 1]); hold on
% plot(NI2D_16_dof1.x, NI2D_16_dof1.y, 'Color', gray_color, ...
%     'DisplayName', 'NI2D', LineStyle='-.'); hold on
% %xlabel('Frequency  (excitation in Hz)');
% ylabel('Backbone response $q_1$ [m]');
% %title('NNM around first resonance ($q_1$)');
% legend show;
% grid on;
% 
% subplot(2,1,2);
% plot([15.9155, f_NNM], [0, -min_amp_NNM(2,:)], ...
%     'DisplayName', 'Simulated NNM', Linestyle='-', Marker='None',Color =[0 0 0 1]); hold on
% plot(NI2D_16_dof2.x, NI2D_16_dof2.y, 'Color', gray_color, ...
%     'DisplayName', 'NI2D', LineStyle='-.'); hold on
% xlabel('Frequency [Hz]');
% ylabel('Backbone response $q_2$ [m]');
% %title('NNM around first resonance ($q_1$)');
% %legend show;
% grid on;
% 
% 
% 
% NI2D_27_dof1 = load('Model_projet_Amplitude_vs_frequency_plot_dof_1_f27hz.mat');
% NI2D_27_dof2 = load('Model_projet_Amplitude_vs_frequency_plot_dof_2_f27hz.mat');
% 
% figure;
% subplot(2,1,1);
% plot([27.566, f_NNM2], [0, -min_amp_NNM2(1,:)], ...
%     'DisplayName', 'Simulated NNM', Linestyle='-', Marker='None',Color =[0 0 0 1]); hold on
% plot(NI2D_27_dof1.x, NI2D_27_dof1.y, 'Color', gray_color, ...
%     'DisplayName', 'NI2D', LineStyle='-.'); hold on
% %xlabel('Frequency  (excitation in Hz)');
% ylabel('Backbone response $q_1$ [m]');
% %title('NNM around second resonance ($q_1$)');
% legend show;
% grid on;
% 
% subplot(2,1,2);
% plot([27.566, f_NNM2], [0, -min_amp_NNM2(2,:)], ...
%     'DisplayName', 'Simulated NNM', Linestyle='-', Marker='None',Color =[0 0 0 1]); hold on
% plot(NI2D_27_dof2.x, NI2D_27_dof2.y, 'Color', gray_color, ...
%     'DisplayName', 'NI2D', LineStyle='-.'); hold on
% xlabel('Frequency [Hz]');
% ylabel('Backbone response $q_2$ [m]');
% %title('NNM around second resonance ($q_1$)');
% %legend show;
% grid on;