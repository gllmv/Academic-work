Ix = 20000; % Inertias of the S/C[kgm^2]
Iy = Ix;
Iz = 25000;
m = 6000; % Mass of the S/C [kg]

% Thrusters configuration
T_x1 = 200;
T_x2 = 50;
T_y = 22;
T_z = 50;

% minimum impulse bits
mib200 = 9;
mib22 = 0.44;
mib50 = 2.5;

% thrusters masses
m200 = 5.7;
m22 = 1.1;
m50 = 2.1;

% initial conditions
x_i = 200;
y_i = 12;
z_i = 30;
u_i = 0;
v_i = 0;
w_i = 0;

%% state space representation of x
A_x = [0 1; 0 0];
B_x = [0 0 0; 1/m 0 0];

%% state space representation of y
A_y = [0 1; 0 0];
B_y = [0 0 0; 0 1/m 0];

%% state space representation of z
A_z = [0 1; 0 0];
B_z = [0 0 0; 0 0 1/m];

%% coupled state space representation of x, y, z
A2 = blkdiag(A_x, A_y, A_z);
B2 = [B_x; B_y; B_z];
C2 = eye(6);
D2 = zeros(6, 3);

%% LQR1
Q1 = diag([8e3, 7.42e6, 2e3, 8e5, 12e2, 5e5]);
R1 = diag([8, 7, 4]);
k1 = lqr(A2, B2, Q1, R1);

%% LQR2
Q2 = diag([5e6, 7e5, 5e6, 8e6, 5e6, 8e6]);
R2 = diag([1, 1, 1]);
k2 = lqr(A2, B2, Q2, R2);

%% closed loop of LQR2
sys = ss(A2-B2*k2, B2, C2, D2);
%step(sys);
S = stepinfo(sys);
step_x = [S(1,1).Overshoot, S(1,1).SettlingTime];
step_y = [S(3,2).Overshoot, S(3,2).SettlingTime];
step_z = [S(5,3).Overshoot, S(5,3).SettlingTime];

fprintf('\nStep response of the approach manoeuver\n')
fprintf('\n       -- x translation -- \n')
fprintf('Settling time: %f seconds\n', step_x(2))
fprintf('Overshoot: %f percents\n', step_x(1))
fprintf('\n       -- y translation -- \n')
fprintf('Settling time: %f seconds\n', step_y(2))
fprintf('Overshoot: %f percents\n', step_y(1))
fprintf('\n       -- z translation -- \n')
fprintf('Settling time: %f seconds\n', step_z(2))
fprintf('Overshoot: %f percents\n', step_z(1))





%% open loop of LQR2
sys = ss(A2, B2, C2, D2);
OL2 = k2 * sys;
margins2 = allmargin(OL2);

%% open loop of LQR1
OL1 = k1 * sys;
margins1 = allmargin(OL1);

%% MASS
% fuel for the first manoeuver
m_fuel1 = calculate_fuel_biss(T_x1 + T_x2, out.mean_t_x1.Data, out.mean_t_x1.Time, out.x.Data, 1, 0.2);
m_fuel2 = calculate_fuel_biss(T_y, out.mean_t_x3.Data, out.mean_t_x3.Time, out.y.Data, 1, 0.2);
m_fuel3 = calculate_fuel_biss(T_z, out.mean_t_x5.Data, out.mean_t_x5.Time, out.z.Data, 1, 0.2);

% fuel for the second manoeuver
m_fuel4 = calculate_fuel_biss(T_x2, out.mean_t_x2.Data, out.mean_t_x2.Time, out.x.Data, 0, 0.2);
m_fuel5 = calculate_fuel_biss(T_y, out.mean_t_x4.Data, out.mean_t_x4.Time, out.y.Data, 0, 0.2);
m_fuel6 = calculate_fuel_biss(T_z, out.mean_t_x5.Data, out.mean_t_x6.Time, out.z.Data, 0, 0.2);

m_fuel_tot = m_fuel1 + m_fuel2 + m_fuel3 + m_fuel4 + m_fuel5 + m_fuel6;

fprintf('\nTotal mass of the fuel: %f kg\n', m_fuel_tot)

% fuel tank
m_tank = Calculate_tank(m_fuel_tot);

fprintf('\nTotal mass of the tank: %f kg\n', m_tank)

% thrusters 
m_thrusters = 2*m200 + 2*m50 + 2*m22 + 2*m50;

% total mass
m_tot = m_fuel_tot+m_tank+m_thrusters;

fprintf('\nTotal mass of the thrust system: %f kg\n', m_tot)

