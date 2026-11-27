%PID dimentionment


set(0, 'DefaultLineLineWidth', 1.4);

    % General Data

m = 6000; %spacecraft mass
coord = [200,12,30]; %starting coordinate
coord_arriv= [0.2,0.2,0.2]; %arriving coordinate tolerance
speed_arriv= [0.1,0.1,0.1]; %arriving speed tolerance

g0 = 9.80665; %constant of gravity
rho_mat = 8000; %density properties
rho_fuel = 1000;
thick_tank = 0.005; %thickness of the tank

    %Jets data (in order 0.1 N,1N,5N,22N,50N,200N)

Mass_thruster = [0.04,0.38,0.48,1.1,2.1,5.7];   % Mass of the thruster available
Isp= [209 , 231 , 253 ,255,255,234];            % Isps of the thrusters available
Thrust = [0.1,1,5,22,50,200];                   % Maximum thrust of the thrusters
Min_imp_bit = [0.005,0.07, 0.1 ,0.44,2.5,9];



A=[0 0;1 0];
B=[1/m; 0];
C=[1 0;0 1];
D=[0;0];

% Qx = [1/(4.5)^2 0;0 1/200^2];
% Rx = 1/(QX*4)^2;
% k_ex_x = lqr(A,B,Qx,Rx);
% 
% Qy=[1/0.15 0;0 1/(12)^2];
% Ry=1/(QY)^2;
% k_ex_y = lqr(A,B,Qy,Ry);
% 
% Qz=[1/0.3 0;0 1/(30)^2];
% Rz=1/(QZ)^2;
% k_ex_z = lqr(A,B,Qz,Rz);

Z =zeros(2, 2);
Zbis = zeros(2, 1);

A_T = [A Z Z;Z A Z;Z Z A];
B_T = [B Zbis Zbis;Zbis B Zbis;Zbis Zbis B];
C_T = [C Z Z;Z C Z;Z Z C];
D_T = [D Zbis Zbis;Zbis D Zbis;Zbis Zbis D];



clear tf;
s = tf('s');        % Create Laplace variable
plant = 1/(s^2*m);


%Thrusters power 


T_1_x = 250;    %Thrust available phase 1 X
T_2_x = 50;     %Thrust available phase 2 X
T_1_y = 22;     %Thrust available Y
T_1_z = 50;


N_prop_X_1 = zeros(1, length(Thrust));
Rem_X_1 = T_1_x;
N_prop_X_2 = zeros(1, length(Thrust));
Rem_X_2 = T_2_x;
N_prop_Y_1 = zeros(1, length(Thrust));
Rem_Y_1 = T_1_y;
N_prop_Z_1 = zeros(1, length(Thrust));
Rem_Z_1 = T_1_z;
for i = length(Thrust):-1:1
    N_prop_X_1(i) = floor(Rem_X_1 / Thrust(i));
    Rem_X_1 = rem(Rem_X_1, Thrust(i));
    N_prop_X_2(i) = floor(Rem_X_2 / Thrust(i));
    Rem_X_2 = rem(Rem_X_2, Thrust(i));
    N_prop_Y_1(i) = floor(Rem_Y_1 / Thrust(i));
    Rem_Y_1 = rem(Rem_Y_1, Thrust(i));
    N_prop_Z_1(i) = floor(Rem_Z_1  / Thrust(i));
    Rem_Z_1 = rem(Rem_Z_1, Thrust(i));
end

N_prop_X_1 = N_prop_X_1(:);
N_prop_X_2 = N_prop_X_2(:);
N_prop_Y_1 = N_prop_Y_1(:);
N_prop_Z_1 = N_prop_Z_1(:);

Min_imp_bit_x_1 = (Min_imp_bit * N_prop_X_1);
Min_imp_bit_x_2 = (Min_imp_bit * N_prop_X_2);
Min_imp_bit_y_1 = (Min_imp_bit * N_prop_Y_1);
Min_imp_bit_z_1 = (Min_imp_bit * N_prop_Z_1);
List_impulse = [Min_imp_bit_x_1,Min_imp_bit_x_2,Min_imp_bit_y_1,Min_imp_bit_z_1 ];

fuel_1_x = calculate_fuel_biss(T_1_x,out.Thrustout_tot.Data(:,1),out.Thrustout_tot.Time,out.Positions.Data(:,1),true,3);
fuel_2_x = calculate_fuel_biss(T_2_x,out.Thrustout_tot.Data(:,1),out.Thrustout_tot.Time,out.Positions.Data(:,1),false,3);
fuel_1_y = calculate_fuel_biss(T_1_y,out.Thrustout_tot.Data(:,2),out.Thrustout_tot.Time,out.Positions.Data(:,2),true,3);
fuel_2_y = calculate_fuel_biss(T_1_y,out.Thrustout_tot.Data(:,2),out.Thrustout_tot.Time,out.Positions.Data(:,2),false,3);
fuel_1_z = calculate_fuel_biss(T_1_z,out.Thrustout_tot.Data(:,3),out.Thrustout_tot.Time,out.Positions.Data(:,3),true,3);
fuel_2_z = calculate_fuel_biss(T_1_z,out.Thrustout_tot.Data(:,3),out.Thrustout_tot.Time,out.Positions.Data(:,3),false,3);

Fuel_consuptions = [fuel_1_x + fuel_2_x ,fuel_1_y + fuel_2_y ,fuel_1_z + fuel_2_z]



time_set_x =tot_settling_time(out.Positions.Data(:,1),out.Positions.Time,0.2);
time_set_y =tot_settling_time(out.Positions.Data(:,2),out.Positions.Time,0.2);
time_set_z =tot_settling_time(out.Positions.Data(:,3),out.Positions.Time,0.2);

time_set_xdot =tot_settling_time(out.Speeds.Data(:,1),out.Speeds.Time,0.1);
time_set_ydot =tot_settling_time(out.Speeds.Data(:,2),out.Speeds.Time,0.1);
time_set_zdot =tot_settling_time(out.Speeds.Data(:,3),out.Speeds.Time,0.1);


setting_times = [time_set_x ,time_set_y,time_set_z,time_set_xdot,time_set_ydot,time_set_zdot]

max_settling_t = max([time_set_x,time_set_y,time_set_z,time_set_xdot,time_set_ydot,time_set_zdot])


tot_fuel = fuel_1_x + fuel_2_x + fuel_1_y + fuel_2_y + fuel_1_z + fuel_2_z
mass_tank = Calculate_tank_l(tot_fuel)


mass_thrusters = 0;
for i= 1 :length(N_prop_X_1)
    mass_thrusters = mass_thrusters +2*Mass_thruster(i)*(N_prop_X_1(i)+N_prop_Y_1(i)+N_prop_Z_1(i)) ;
end
mass_thrusters

mass_total_thrusters = mass_thrusters + tot_fuel + mass_tank


m=6000;



%sisotool analysis of the PID controlers chosen in the representation

% %proximity controler in x
 clear tf;
 s = tf('s');        % Create Laplace variable
 plant = 1/(s^2*m);
% trans = 755+s*13328 ;
% sisotool(plant*trans)
% 
% %proximity controler in y
% trans = 120*4+s*3600*4;
% sisotool(plant*trans)
% 
% %proximity controler in z
% 
% trans = 57.5*6+9+s*1800*6 ;
%sisotool(plant*trans)