% SIMULINK SETUP SCRIPT
clearvars; close all; clc;

%% Parameters
V_MAX = 100; % Volts

beta = deg2rad(63.4);
Resist = 50; % Ohms
N = 1; % Torque constant
Iw = 0.60922; % Reaction Wheel Inertia (kg*m^2)
c_fric = 1e-4; % Friction coefficient (Nm/(rad/s))

Ixx = 20000; Iyy = 20000; Izz = 25000; % Spacecraft Inertias (kg*m^2)
I_sc = diag([Ixx, Iyy, Izz]); % SC Inertia Matrix
I_diag = [Ixx, Iyy, Izz]; % For easier access in original script logic

% State representation (for A_sys, B_sys if using them directly)
alphax = sin(beta)/I_diag(1)*(N^2/Resist+c_fric);
alphay = sin(beta)/I_diag(2)*(N^2/Resist+c_fric);
alphaz = cos(beta)/I_diag(3)*(N^2/Resist+c_fric);

A = [zeros(3), eye(3);
     zeros(3), diag([-2*alphax*sin(beta) - (alphax*I_diag(1))/(Iw*sin(beta)),...
                     -2*alphay*sin(beta) - (alphay*I_diag(2))/(Iw*sin(beta)),...
                     -4*alphaz*cos(beta) - (alphaz*I_diag(3))/(Iw*cos(beta))])];
                 
B_diag = [N*sin(beta)/(Resist*I_diag(1)), N*sin(beta)/(Resist*I_diag(2)), ...
                   N*cos(beta)/(Resist*I_diag(3))];
B = [zeros(3); diag(B_diag)];

% Initials
d2r = pi/180;
r2d = 180/pi; % For plotting if sending data to workspace
rpm_conv = 60 / (2*pi); % For plotting

att_init = [15; -20; -12]* d2r;
rates_init = [0; 0; 0]; % rad/s
x0_state = [att_init; rates_init]; % [phi, theta, psi, p, q, r]

omega_RW_init = [0; 0; 0; 0]; % rad/s

% Simulation Time
dt = 0.01; % Consider if you need fixed step for specific blocks
T_end = 350;

% Control Allocation
M_alloc = [1  0 -1  0; 0  1  0 -1; 1  1  1  1];
M_alloc_p = pinv(M_alloc); % Pseudo-inverse for control distribution

% Time manoeuvre approximation (for reference trajectory)
T_man_r = 120;
T_man_p = 100;
T_man_y = 120;
T_man_vec = [T_man_r; T_man_p; T_man_y];

% Target Attitude
att_tgt = [0; 0; 0]* d2r;

%% PID controller Gains
Kp_pid_gains = zeros(3,1); Ki_pid_gains = zeros(3,1); Kd_pid_gains = zeros(3,1);
Kp_pid_gains(1) = 411.663*5;   Ki_pid_gains(1) = 0;       Kd_pid_gains(1) = 1040.9655*48;
Kp_pid_gains(2) = 329.3304*5.49;  Ki_pid_gains(2) = 0;       Kd_pid_gains(2) = 830.9724*54;
Kp_pid_gains(3) = 685.021*5.4;   Ki_pid_gains(3) = 0;       Kd_pid_gains(3) = 1740.607*53;

disp('Simulink parameters loaded into workspace.');