Ix = 20000; % Inertias of the S/C [kgm^2]
Iy = Ix;
Iz = 25000;
m = 6000; % Mass of the S/C [kg]


c = 1e-4;  % Friction coefficient of the RWs [Nm/(rad/s)]
N = 0.7;% Torque constant of the motors [Nm/A]
R = 50;    % Armature resistance of the motors [ohms]
beta = deg2rad(63.4); % Inclination of the RWs [deg]


rho_w = 8000;   % Density of stainless steel
rw = 0.18; % Radius of the RWs [m]
hw = 0.013; % Height of the RWs [m]
%mw = pi * rw^2 * hw * rho_w;    % Mass of each RW [kg]
mw = 9.548;
formatSpec = 'Total mass of the RW system is %f kg\n';
m_sys = 4*mw+4*N/2;
fprintf(formatSpec, m_sys)
%Iw = 0.5 * mw * rw^2    % Inertia of each RW [kgm^2]
Iw = 0.60922;

%% initial conditions
roll_i = deg2rad(15);
pitch_i = deg2rad(-20);
yaw_i = deg2rad(-12);
p_i = 0; 
q_i = 0; 
r_i = 0;

%% state space representation of roll only
A22_roll = -((2*sin(beta)^2)/Ix)*(N^2/R + c) - (1/Iw) * (N^2/R + c);
B21_roll = (sin(beta) * N) / (Ix * R);

A_roll = [0 1; 0 A22_roll];
B_roll = [0; B21_roll];
C_roll = eye(2);
D_roll = zeros(2, 1);

%% LQR for roll
Q_roll = diag([5.5e6, 1.5e10]);
R_roll = 20;
k_roll = lqr(A_roll, B_roll, Q_roll, R_roll)

%% open loop of LQR for roll
OL_roll = k_roll * ss(A_roll, B_roll, C_roll, D_roll);
%fprintf('\nPitch margins\n')
margins_roll = allmargin(OL_roll);
margins_roll.GainMargin

%% state space representation of pitch
A22_pitch = -((2*sin(beta)^2)/Iy)*(N^2/R + c) - (1/Iw) * (N^2/R + c);
B21_pitch = (sin(beta) * N) / (Iy * R);

A_pitch = [0 1; 0 A22_pitch];
B_pitch = [0; B21_pitch];
C_pitch = eye(2);
D_pitch = zeros(2, 1);

%% LQR for pitch
Q_pitch = diag([5.5e6, 1e8]);
R_pitch = 35;
k_pitch = lqr(A_pitch, B_pitch, Q_pitch, R_pitch)

%% open loop of LQR for pitch
OL_pitch = k_pitch * ss(A_pitch, B_pitch, C_pitch, D_pitch);
%fprintf('\nPitch margins\n')
margins_pitch = allmargin(OL_pitch);

%% state space representation of yaw 
gamma = N^2/R + c;
K1 = -1/Iw * gamma - 4*gamma*cos(beta)^2 / Iz;
K2 = N*cos(beta)/(R*Iz);

A_yaw = [0 1; 0 K1];
B_yaw = [0; K2];
C_yaw = eye(2);
D_yaw = zeros(2, 1);

%% LQR for yaw
Q_yaw = diag([5.5e6, 1.2e10]);
R_yaw = 6.1;
k_yaw = lqr(A_yaw, B_yaw, Q_yaw, R_yaw);

%% open loop of LQR for yaw
OL_yaw = k_yaw * ss(A_yaw, B_yaw, C_yaw, D_yaw);
margins_yaw = allmargin(OL_yaw);
%disp(margins_yaw.GainMargin);
%disp(margins_yaw.PhaseMargin);

