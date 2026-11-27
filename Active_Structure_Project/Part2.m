% Part 2 of the active structure project - Guillaume V. 2025

clear all ; close all ; clc ;
addpath(fullfile(pwd,'Utilities'))
addpath(fullfile(pwd,'Measurements'))

% Bodeplot settings
function applyBodeStyle(h)
    opts = getoptions(h);

    % --- Global text style
    opts.Title.String = '';
    opts.Title.Interpreter  = 'latex';
    opts.Title.FontSize   = 13.2;


    opts.XLabel.Interpreter  = 'latex';
    opts.XLabel.FontSize  = 13.2;
    
    opts.YLabel.Interpreter  = 'latex';
    opts.YLabel.FontSize  = 13.2;
    
    % Tick labels font

    opts.TickLabel.FontSize = 10.8;
    
    opts.InputLabels.Interpreter  = 'latex';
    opts.InputLabels.FontSize = 10.8;
    opts.OutputLabels.Interpreter  = 'latex';
    opts.OutputLabels.FontSize = 10.8;


    % --- Labels / units
    opts.FreqUnits = 'Hz';
    opts.MagUnits = 'dB';
    opts.PhaseUnits = 'deg';
    opts.XLabel.String  = "Frequency";
    opts.YLabel.String   = ["Magnitude"; "Phase"];


    % --- Grid / lines
    opts.Grid = 'on';
    opts.PhaseWrapping = 'off';

    setoptions(h, opts);
end


% Bode options
BodeOpts = bodeoptions;
BodeOpts.FreqUnits = 'Hz';
BodeOpts.MagUnits = 'abs';
BodeOpts.FreqScale = 'log';
BodeOpts.MagScale = 'log';
BodeOpts.Grid = 'on';
% BodeOpts.FontName = 'Times New Roman'; 
% BodeOpts.Label.FontSize = 10.8;
% BodeOpts.FontSize = 13.2;  
% BodeOpts.TickLabel.FontSize = 10.8;
% BodeOpts.XLim = {[0.01 10]}; 

set(groot, 'defaultTextInterpreter','latex');
set(groot, 'defaultAxesTickLabelInterpreter','latex');
set(groot, 'defaultLegendInterpreter','latex');
set(groot, 'DefaultAxesFontName','Times New Roman');
set(groot, 'defaultAxesFontSize',13.2);
set(groot,'defaultTextFontSize',10.8);
set(groot,'defaultLegendFontSize',10.8);
set(groot, 'defaultLineLineWidth',2);

% Parameters of the 2 DOF system
% Use ureal to see the dispertion in action on the system

%                           System characteristics                Description                                         Units
M = 1921; % ureal('M',1921, 'Percentage' ,10);                              % System mass                                         [kg]
k1 = 3.8e5; % ureal('k1',3.8e5,'Percentage',10);                             % Stifness of spring 1                                [N/m]
k2 = 1e5; % ureal('k2',1e5,'Percentage',10);                               % Stifness of spring 2                                [N/m]
kh = 1; % ureal('kh',1,'Percentage',10);                                 % Horizontal sensor stiffness                         [N/m]
kv = 4; % ureal('kv',4,'Percentage',10);                                 % Vertical sensor stiffness                          [N/m]

b = .5;                                                             % Half length of the base                             [m]

h = .3; %ureal('h',.3,'Percentage',10);                                  % Height of the center                                [m]
hf = .02; %ureal('hf',0.02,'Percentage',10);                              % Position of the actuators                           [m]
lf = .5; %ureal('lf',.5,'Percentage',10);                                % Position of the actuators                           [m]
lv = .1; %ureal('lv',.1,'Percentage',10);                                % Position of the vertical sensor                     [m]

lk = .5;                                                            % Position of the springs                             [m]
g = 9.81;                                                           % Gravity acceleration                                [m/s^2]
m = 0.3;                                                            % Sensor proof mass                                   [kg]
I = M*h*h+M*(1/12)*(4*h*h+(lk+b)^2);                                % Inertia wrt rotation joint                          [kgm^2]
c1 = 2;                                                             % Damper 1                                            [kg/s]
c2 = 6;                                                             % Damper 2                                            [kg/s]
ch = 1e-2;                                                          % Horizontal sensor damping                           [kg/s]
cv = 1e-2;                                                          % Vertical sensor damping                             [kg/s]

% Mass matrix
M_matrix =      [M+m    -M*h    0       0;
                -M*h    I       0       0;
                0       0       m       0;
                0       0       0       m];

% Stiffness matrix
K = [-(k1+kh)              kh*(2*h)                kh               0;
      kh*(2*h)    (-k2*lk^2+(M+2*m+2*m)*g*h-kv*lv^2-kh*(2*h)^2)  -m*g-kh*(2*h)   -kv*lv;
      kh                 -m*g-kh*(2*h)                          -kh               0
      0                        -kv*lv                             0              -kv];


% Damping matrix
C_dmp = [-c1 0 0 0; 0 (-c2*lk*lk) 0 0; 0 0 -ch 0; 0 0 0 -cv ];

% Input matrix
B_matrix = [ 1 0 k1 -(M)*g; -hf -lf 0 k2*lk*lk; 0 0 0 0; 0 0 0 0];

% State space matrices 
A = [zeros(4),eye(4);M_matrix\K,M_matrix\C_dmp];
B = [zeros(4,4);M_matrix\B_matrix];
C = diag([1, 1, -1, -1])*[[1 -2*h 0 0; 0 1 0 0; -1 2*h 1 0; 0 lv 0 1],zeros(4,4)]; % To shift the phase
% C = [[1 -2*h 0 0; 0 1 0 0; -1 2*h 1 0; 0 lv 0 1],zeros(4,4)];                    % No shift in phase
D = zeros(4,4);

% Construct system
sys = ss(A,B,C,D);
sys.InputName  = {'$f_1$','$f_2$','$w_x$','$w_{\theta}$'};
sys.OutputName = {'$x_s$','$\theta$','$x_h$','$x_v$'};
sys.StateName  = {'$x$','$\theta$','$x_m$','$x_n$','$dx$','$d\theta$','$dx_m$','$dx_n$'};
isstable(sys);






figure;
hbode = bodeplot(sys(3:4,1:2));
applyBodeStyle(hbode);

% Closed Loop with controlers

%% Centralized Controler -- Enable control with non-collocated actuation / sensing devices %%

% Jacobian matrices

J =  [1 -2*h;
    0 -lv];
%[1 -2*h.NominalValue ; 0 -lv.NominalValue];

Jf = [1 -hf;
    0 -lf];
%[1 -hf.NominalValue; 0 -lf.NominalValue];

JfT = [1 0;
    -hf -lf];
%[1 0 ; -hf.NominalValue -lf.NominalValue];
sys_decoupled = pinv(J) * sys(3:4,1:2) * pinv(JfT);
sys_decoupled.InputName  = {'$\mathrm{F_x}$','$\mathrm{M_{\theta}}$'};
sys_decoupled.OutputName = {'x','$\mathrm{\theta}$'};

% figure;
% hbode = bodeplot(sys_decoupled,BodeOpts);
% applyBodeStyle(hbode);
% title("Off-control system in absolute coordiate")
% legend('Regular Plant');


% Controlers


% % Lead lag F_x to x
% 
% lead = zpk(-7e3, -7e4, 1);
% lag = zpk(-6.0*2e-1, -1.8*2e-2, 1);
% HP = zpk(0,-0.01*2*pi,1);
% PI = zpk(-10*2*pi,0,1);
% Kd = 1;
% wd = 1*pi*3;
% D =zpk(0, -wd, Kd*wd);
% PID = PI+D;
% C_x = 7e8*PID^2*lead;%*lag;
% 
% % Lead lag M_theta to theta
% 
% lead = zpk(-7e3, -7e4, 1);
% lag = zpk(-1e1, -1e-1, 1);
% PI = zpk(-60*2*pi,0,1);
% Kd = 6;
% wd = 2*pi*2;
% D =zpk(0, -wd, Kd*wd);
% PID = PI+D;
% C_theta = 1e7*PID^2*lead;


% Lead lag F_x to x (filter)

zero_leadx = realp('z_leadx',1e2);
zero_leadx.Minimum = 1e1;
zero_leadx.Maximum = 1e3;
zero_leadx.Free = 1;

pole_leadx = realp('p_leadx',1e4);
pole_leadx.Minimum = 1e3;
pole_leadx.Maximum = 1e5;
pole_leadx.Free = 1;

zero_lagx = realp('z_lagx',1e-1);
zero_lagx.Minimum = 1e-2;
zero_lagx.Maximum = 1e0;
zero_lagx.Free = 1;

pole_lagx = realp('p_lagx',1e4);
pole_lagx.Minimum = 1e3;
pole_lagx.Maximum = 1e5;
pole_lagx.Free = 1;

lead = tf([1 -zero_leadx], [1 -pole_leadx]);
lag = tf([1 -zero_lagx], [1 -pole_lagx]);
HP = zpk(0,-0.01*2*pi,1);
PI = zpk(-10*2*pi,0,1);
Kd = 1;
wd = 1*pi*10;
Der =zpk(0, -wd, Kd*wd);
PID = PI+Der;
C_x = 2.7e10*lag*lead*HP;
figure;

bodeplot(PID,Der,BodeOpts)


% Lead lag M_theta to theta


zero_leadtheta = realp('z_leadtheta',9e2);
zero_leadtheta.Minimum = 9e1;
zero_leadtheta.Maximum = 9e3;
zero_leadtheta.Free = 1;

pole_leadtheta = realp('p_leadtheta',9e4);
pole_leadtheta.Minimum = 9e3;
pole_leadtheta.Maximum = 5e5;
pole_leadtheta.Free = 1;

zero_lagtheta = realp('z_lagtheta',1e-1);
zero_lagtheta.Minimum = 1e-2;
zero_lagtheta.Maximum = 1e0;
zero_lagtheta.Free = 1;

pole_lagtheta = realp('p_lagtheta',1e-3);
pole_lagtheta.Minimum = 1e-4;
pole_lagtheta.Maximum = 1e-2;
pole_lagtheta.Free = 1;

lead = tf([1 -zero_leadtheta], [1 -pole_leadtheta]);
lag = tf([1 -zero_lagtheta], [1 -pole_lagtheta]);
HP = zpk(0,-0.01*2*pi,1);
PI = zpk(-60*2*pi,0,1);
Kd = 6;
wd = 2*pi*2;
Der =zpk(0, -wd, Kd*wd);
PID = PI+Der;
C_theta = 5e10*lag*lead*HP;

 
C_total = [C_x    0  ;
           0 C_theta];

%overall controler
C_centralized = pinv(JfT)* C_total *pinv(J);

sys_open_loop = pinv(J)*sys(3:4,1:2)*C_centralized*J;
sys_open_loop1 = sys_open_loop(1,2);


figure;
bode(sys_open_loop1);


%wcoption = wcOptions('MussvOptions',['a','g3']);

% [wcg,wcu,info] = wcgain(sys_open_loop1,{1,100}); %, wcoption);

% sys_open_loop1.Blocks.h.NominalValue = wcu.h;
% sys_open_loop1.Blocks.hf.NominalValue = wcu.hf;
% sys_open_loop1.Blocks.k1.NominalValue = wcu.k1;
% sys_open_loop1.Blocks.k2.NominalValue = wcu.k2;
% sys_open_loop1.Blocks.kh.NominalValue = wcu.kh;
% sys_open_loop1.Blocks.kv.NominalValue = wcu.kv;
% sys_open_loop1.Blocks.lf.NominalValue = wcu.lf;
% sys_open_loop1.Blocks.lv.NominalValue = wcu.lv;
% sys_open_loop1.Blocks.M.NominalValue = wcu.M;



[Gm, Pm, ~, ~] = margin(sys_open_loop(1,1));
fprintf('Main control w_x : Gain margin: %.2f   Phase margin: %.2f \n',20*log10(Gm),Pm);
figure('Position', [100 100 859 430]);
bode_latex({sys_open_loop(1,1)},{'x Open Loop'},'',1);

[Gm, Pm, ~, ~] = margin(sys_open_loop(1,2));
fprintf('Side control w_x : Gain margin: %.2f   Phase margin: %.2f \n',20*log10(Gm),Pm);

[Gm, Pm, ~, ~] = margin(sys_open_loop(2,1));
fprintf('Side control $w_{\theta}$ : Gain margin: %.2f   Phase margin: %.2f \n',20*log10(Gm),Pm);

[Gm, Pm, ~, ~] = margin(sys_open_loop(2,2));
fprintf('Main control $w_{\theta}$ : Gain margin: %.2f   Phase margin: %.2f \n',20*log10(Gm),Pm);
figure('Position', [100 100 859 430]);
bode_latex({sys_open_loop(2,2)},{'$\theta$ Open Loop'},'',1);

% sisotool(7e8*sys_decoupled(2,1));

sys_closed = feedback(sys, C_centralized,[1 2],[3 4]);
sys_closed_decoupled =  pinv(J) * sys_closed(3:4,1:2) * pinv(JfT);
sys_closed_decoupled.InputName  = {'$\mathrm{F_x}$','$\mathrm{M_{\theta}}$'};
sys_closed_decoupled.OutputName = {'x','$\mathrm{\theta}$'};



figure;
hbode = bodeplot(sys_open_loop,BodeOpts);
title("Open loop system in absolute coordiate");
applyBodeStyle(hbode);

figure;
hbode = bodeplot(sys_decoupled,sys_closed_decoupled,BodeOpts); %sys(3:4,1:2),
legend('Uncontroled plant','Controled plant');
%title("Closed loop system in decoupled coordiate");
applyBodeStyle(hbode);

figure;
hbode = bodeplot(sys(1:2,3:4),sys_closed(1:2,3:4),BodeOpts); %sys(3:4,1:2),
legend('Uncontroled plant','Controled plant');
%title("Overall controlled plant");
applyBodeStyle(hbode);


%% 

% fs = 1000;          % sample rate (Hz)
% T  = 10*60;              % duration (s)
% t  = (0:1/fs:T-1/fs);
% f0 = 0.1;             % start freq (Hz)
% f1 = 10;          % end freq (Hz)
% u = chirp(t, f0, T, f1, 'logarithmic');   % sine sweep
% nu = size(sys.B,2);
% U = zeros(length(t), nu);
% U(:,3) = u;   
% 
% [y,t_out,x] = lsim(sys_closed,U,t);
% [y_nc,t_out_nc,x_nc] = lsim(sys,U,t);
% 
% figure;
% plot(t_out(:,1), y(:,1:2)); grid on;
% xlabel('Time (s)'); ylabel('Output');
% title('Sinesweep response for a perturation $w_x$ on controled system')
% legend('$x_s$','$\theta$');
% 
% figure;
% plot(t_out_nc(:,1), y_nc(:,1:2)); grid on;
% xlabel('Time (s)'); ylabel('Output');
% title('Sinesweep response for a perturation $w_x$ on uncontroled system')
% legend('$x_s$','$\theta$');
% 
% U = zeros(length(t), nu);
% U(:,4) = u;   
% 
% [y,t_out,x] = lsim(sys_closed,U,t);
% [y_nc,t_out_nc,x_nc] = lsim(sys,U,t);
% 
% figure;
% plot(t_out(:,1), y(:,1:2)); grid on;
% xlabel('Time (s)'); ylabel('Output');
% title('Sinesweep response for a perturation $w_{\theta}$ on controled system')
% 
% legend('$x_s$','$\theta$');
% 
% 
% figure;
% plot(t_out_nc(:,1), y_nc(:,1:2)); grid on;
% xlabel('Time (s)'); ylabel('Output');
% title('Sinesweep response for a perturation $w_{\theta}$ on uncontroled system')
% 
% legend('$x_s$','$\theta$');
% 
% f=0.1;
% u = sin(2*pi*f*t);
% U = zeros(length(t), nu);
% U(:,4) = u;   
% 
% [y,t_out,x] = lsim(sys_closed,U,t);
% [y_nc,t_out_nc,x_nc] = lsim(sys,U,t);
% 
% figure;
% plot(t_out(:,1), y(:,1:2)); grid on;
% xlabel('Time (s)'); ylabel('Output');
% title('Sinesweep response for a perturation $w_{\theta}$ on controled system')
% 
% legend('$x_s$','$\theta$');
% 
% 
% figure;
% plot(t_out_nc(:,1), y_nc(:,1:2)); grid on;
% xlabel('Time (s)'); ylabel('Output');
% title('Sinesweep response for a perturation $w_{\theta}$ on uncontroled system')
% 
% legend('$x_s$','$\theta$');
% 
% 
% u = sin(2*pi*f*t);
% U = zeros(length(t), nu);
% U(:,3) = u;   
% 
% [y,t_out,x] = lsim(sys_closed,U,t);
% [y_nc,t_out_nc,x_nc] = lsim(sys,U,t);
% 
% figure;
% plot(t_out(:,1), y(:,1:2)); grid on;
% xlabel('Time (s)'); ylabel('Output');
% title('Sinesweep response for a perturation $w_{\theta}$ on controled system')
% 
% legend('$x_s$','$\theta$');
% 
% 
% figure;
% plot(t_out_nc(:,1), y_nc(:,1:2)); grid on;
% xlabel('Time (s)'); ylabel('Output');
% title('Sinesweep response for a perturation $w_{\theta}$ on uncontroled system')
% 
% legend('$x_s$','$\theta$');


% ASD of the system

set(groot, 'defaultAxesFontSize',1.5*13.2);
set(groot,'defaultTextFontSize',1.5*10.8);
set(groot,'defaultLegendFontSize',1.5*10.8);


fprintf('*** Power spectral density \n')
GND_PSD = load('GroundMotion (2).mat');
freq = GND_PSD.GroundMotion.Freq; 
PSD_GND = GND_PSD.GroundMotion.PSD_wX;
PSD_THETA = GND_PSD.GroundMotion.PSD_wTheta; 


T_var = tf(0.5,1);
B_var = tf(0.25,1);

sys_aug = sys;
sys_augc = feedback(sys, T_var*B_var*C_centralized,[1 2],[3 4]);
sys_augc.InputName = { '$f_1$','$f_2$','$w_x$', '$w_{\theta}$'}; %ẇ
sys_augc.OutputName = {'$x_s$','$\theta$','$x_h$','$x_v$'};

w = 2*pi*freq;           % rad/s
N = numel(w);

STResp  = freqresp(sys_aug , w);   % size: [2 x 5 x N]
STRespc = freqresp(sys_augc, w);

Sx_open  = zeros(N,1);
Sx_closed= zeros(N,1);

Stheta_open = zeros(N,1);
Stheta_closed = zeros(N,1);

for p = 1:N
    jw = 1j*w(p);

    S_ground_x_open   = abs(STResp(1,3,p))^2 * PSD_GND(p);
    S_ground_x_closed = abs(STRespc(1,3,p))^2 * PSD_GND(p);

    S_ground_t_open   = abs(STResp(1,4,p))^2 * PSD_GND(p);
    S_ground_t_closed = abs(STRespc(1,4,p))^2 * PSD_GND(p);

    % Total PSD of x
    Sx_open(p)   = S_ground_x_open + S_ground_t_open ;
    Sx_closed(p) = S_ground_x_closed + S_ground_t_closed ;


    S_theta_x_open   = abs(STResp(2,3,p))^2 * PSD_GND(p);
    S_theta_x_closed = abs(STRespc(2,3,p))^2 * PSD_GND(p);

    S_theta_t_open   = abs(STResp(2,4,p))^2 * PSD_GND(p);
    S_theta_t_closed = abs(STRespc(2,4,p))^2 * PSD_GND(p);


    % Total PSD of x
    Stheta_open(p)   = S_theta_x_open + S_theta_t_open ;
    Stheta_closed(p) = S_theta_x_closed + S_theta_t_closed ;
end

figure;
loglog(freq, sqrt(Sx_closed), freq, sqrt(Sx_open));
xlabel('Frequency (Hz)');
ylabel('ASD ($\mathrm{m/Hz^{0.5}}$)');
legend('Closed Loop x ASD','Plant x ASD');
grid on;

figure;
loglog(freq, sqrt(Stheta_closed), freq, sqrt(Stheta_open));
xlabel('Frequency (Hz)');
ylabel('ASD ($\mathrm{1/Hz^{0.5}}$)');
legend('Closed Loop $\theta$ ASD','Plant $\theta$ ASD');
grid on;


set(groot, 'defaultAxesFontSize',13.2);
set(groot,'defaultTextFontSize',10.8);
set(groot,'defaultLegendFontSize',10.8);


%% Sensitivity analysis %%


% Horizontal actuator positions
hf_vec = [0.02 0.1 0.2 0.3 0.6];

% Store systems in a cell array
sys_list = cell(1, numel(hf_vec));

for i = 1:numel(hf_vec)
    % Input matrix for this hf
    B_matrix_h = [ 1           0      k1      -(M)*g; 
                -hf_vec(i)  -lf     0       k2*lk*lk; 
                 0           0      0        0; 
                 0           0      0        0];

    Bh = [zeros(4,4); M_matrix\B_matrix_h];
    sys_list{i} = ss(A,Bh,C,D);
    sys_list{i}.InputName  = {'$f_1$','$f_2$','$w_x$','$w_{\theta}$'};
    sys_list{i}.OutputName = {'$x_s$','$\theta$','$x_h$','$x_v$'};
    sys_list{i}.StateName  = {'$x$','$\theta$','$x_m$','$x_n$','$dx$','$d\theta$','$dx_m$','$dx_n$'};
end

% Plot all Bode plots on a single figure
figure('Position', [100 100 859 430]);
t = tiledlayout(1,2);
t.TileSpacing = 'compact';
nexttile;
for i = 1:numel(hf_vec)
    hbode = bodeplot(sys_list{i}(3,1),':' );  % Only input f1
    applyBodeStyle(hbode);
    hold on;    
end           
grid on;
nexttile;
for i = 1:numel(hf_vec)
    hbode = bodeplot(sys_list{i}(4,1),':' );  % Only input f1
    applyBodeStyle(hbode);
    hold on;    
end  
opts = getoptions(hbode);
opts.YLabel.String = [""; ""];
setoptions(hbode, opts);
grid on;
legend("hf = 0.02","hf = 0.1","hf = 0.20","hf = 0.3","hf = 0.6",'Location','southwest');
%title("Bode plot: response to input f1");




% Vertical actuator positions
lf_vec = [0.5 0.3 0.05 0];

% Store systems in a cell array
sys_list = cell(1, numel(lf_vec));

for i = 1:numel(lf_vec)
    % Input matrix for this hf
    B_matrix = [ 1           0      k1      -(M)*g; 
                -hf  -lf_vec(i)     0       k2*lk*lk; 
                 0           0      0        0; 
                 0           0      0        0];

    B = [zeros(4,4); M_matrix\B_matrix];
    sys_list{i} = ss(A,B,C,D);
    sys_list{i}.InputName  = {'$f_1$','$f_2$','$w_x$','$w_{\theta}$'};
    sys_list{i}.OutputName = {'$x_s$','$\theta$','$x_h$','$x_v$'};
    sys_list{i}.StateName  = {'$x$','$\theta$','$x_m$','$x_n$','$dx$','$d\theta$','$dx_m$','$dx_n$'};
end

% Plot all Bode plots on a single figure

figure('Position', [100 100 859 430]);
t = tiledlayout(1,2);
t.TileSpacing = 'compact';
nexttile;
for i = numel(lf_vec):numel(lf_vec)
    hbode = bodeplot(sys_list{i}(3,2),':' );  % Only input f1
    applyBodeStyle(hbode);
    hold on;    
end      
grid on;
nexttile;
for i = numel(lf_vec):numel(lf_vec)
    hbode = bodeplot( sys_list{i}(4,2),':' );  % Only input f1
    applyBodeStyle(hbode);
    hold on;    
end 
opts = getoptions(hbode);
opts.YLabel.String = [""; ""];
setoptions(hbode, opts);
grid on;
legend("lf = 0.5","lf = 0.3","lf = 0.05","lf = 0",'Location','southwest');
%title("Bode plot: response to input f2");




% Vertical inertial sensor positions

lv_vec = [0.6 0.5 0.3 0.1];

% Store systems in a cell array
sys_list = cell(1, numel(lv_vec));

for i = 1:numel(lv_vec)
    % Stiffness matrix
    K_v = [-(k1+kh)              kh*(2*h)                kh               0;
          kh*(2*h)    (-k2*lk^2+(M+2*m+2*m)*g*h-kv*lv_vec(i)^2-kh*(2*h)^2)  -m*g-kh*(2*h)   -kv*lv_vec(i);
          kh                 -m*g-kh*(2*h)                          -kh               0;
          0                        -kv*lv_vec(i)                             0              -kv];


    % Damping matrix
    C_dmp = [-c1 0 0 0; 0 (-c2*lk*lk) 0 0; 0 0 -ch 0; 0 0 0 -cv ];

    % Input matrix
    B_matrix = [ 1 0 k1 -(M)*g; -hf -lf 0 k2*lk*lk; 0 0 0 0; 0 0 0 0];

    % State space matrices 
    A = [zeros(4),eye(4);M_matrix\K_v,M_matrix\C_dmp];
    B = [zeros(4,4);M_matrix\B_matrix];
    C_v = diag([1, 1, -1, -1])*[[1 -2*h 0 0; 0 1 0 0; -1 2*h 1 0; 0 lv_vec(i) 0 1],zeros(4,4)]; % To shift the phase
    % C = [[1 -2*h 0 0; 0 1 0 0; -1 2*h 1 0; 0 lv 0 1],zeros(4,4)];                    % No shift in phase
    D = zeros(4,4);

    sys_list{i} = ss(A,B,C_v,D);
    sys_list{i}.InputName  = {'$f_1$','$f_2$','$w_x$','$w_{\theta}$'};
    sys_list{i}.OutputName = {'$x_s$','$\theta$','$x_h$','$x_v$'};
    sys_list{i}.StateName  = {'$x$','$\theta$','$x_m$','$x_n$','$dx$','$d\theta$','$dx_m$','$dx_n$'};
end

% Plot all Bode plots on a single figure
figure('Position', [100 100 859 430]);
for i = 1:numel(lv_vec)
    hbode = bodeplot( [sys_list{i}(4,1),sys_list{i}(4,2)],':' );  % Only input f1
    applyBodeStyle(hbode);
    hold on;    
end         
grid on;
legend("lv =0.6","lv = 0.5","lv = 0.3","lv = 0.1",'Location','southwest');
%title("Bode plot: impact of position lv");


% Loop 

figs = findall(0,'Type','figure');
figNums = arrayfun(@(f) f.Number, figs);
[~, idx] = sort(figNums);
figs_sorted = figs(idx);
for k = 1:numel(figs_sorted)
    fig = figs_sorted(k);
    set(fig, 'Color', 'w', 'Renderer', 'painters');
    outFile = sprintf('resultats_2_%d.pdf', k);
    if isfile(outFile)
        delete(outFile);
    end
    exportgraphics(fig, outFile, ...
        'ContentType','vector', ...
        'BackgroundColor','none');   % or 'white' if you prefer
end