%Part2: thrust calculation for optimal docking

% The goal of this part is to compute the fastest docking traajectory and thruster layout possible and its theoreticlal settling time
% We have to iterate the code multiple times in order to have the total mass requirement under 60 kg
% Final convergence layout is found by default on the file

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


N_prop_X= [0,1,2,0,1,1]; % You can change here the layout of X, the optimum Y and Z layout will be arranged proportionnaly




QX = Thrust(6)*N_prop_X(6)+ Thrust(5)*N_prop_X(5) + Thrust(4)*N_prop_X(4) + Thrust(3)*N_prop_X(3) + Thrust(2)*N_prop_X(2) + Thrust(1)*N_prop_X(1)   %best motion : linear motion


%Calculate number of thruster for Y and Z proportionnaly

N_prop_Y= [0,0,0,0,0,0];
N_prop_Z= [0,0,0,0,0,0];

Rem_Y = QX*(coord(2)/coord(1))
Rem_Z = QX*(coord(3)/coord(1))

for i = length(N_prop_X):-1:1 
        N_prop_Y(i) = floor(Rem_Y/Thrust(i));
        Rem_Y = rem(Rem_Y,Thrust(i)) ;
        N_prop_Z(i) = floor(Rem_Z/Thrust(i));
        Rem_Z = rem(Rem_Z,Thrust(i));
    end
N_prop_Y
N_prop_Z

QY = Thrust(6)*N_prop_Y(6)+ Thrust(5)*N_prop_Y(5) + Thrust(4)*N_prop_Y(4) + Thrust(3)*N_prop_Y(3) + Thrust(2)*N_prop_Y(2) + Thrust(1)*N_prop_Y(1)   %QX * 12/200
QZ = Thrust(6)*N_prop_Z(6)+ Thrust(5)*N_prop_Z(5) + Thrust(4)*N_prop_Z(4) + Thrust(3)*N_prop_Z(3) + Thrust(2)*N_prop_Z(2) + Thrust(1)*N_prop_Z(1)   %QX * 30/200
% 97.7323 kg


NX = QX/m;
NY = QY/m;
NZ = QZ/m;

tau = 77.45;
tf = 1000;
steps = 100000;
dt = tf/steps;
t = 0:dt:tf;

% initiate variables

X = zeros(size(t)); % vector to store all the values of X
XDot = zeros(size(t)); % vector to store all the values of X dot
Xsgn = zeros(size(t)); % vector to store all the values of the signs
QXvect = zeros(size(t)); % vector to store all the values of the X thrust
X(1) = coord(1); % initial condition
XDot(1) = 0; %initial condition
Xsgn(1) = 1; %initial condition 
QXvect = QX*Xsgn(1);
tau_x =  coord(1)/(2*sqrt((coord(1)*QX)/m))

Y = zeros(size(t)); % vector to store all the values of Y
YDot = zeros(size(t)); % vector to store all the values of Y dot
Ysgn = zeros(size(t)); % vector to store all the values of the signs
QYvect = zeros(size(t)); % vector to store all the values of the Y thrust
Y(1) = coord(2); % initial condition
YDot(1) = 0; %initial condition
Ysgn(1) = 1; %initial condition 
QYvect(1) = QY*Ysgn(1);
tau_y = coord(2)/(2*sqrt((coord(2)*QY)/m))

Z = zeros(size(t)); % vector to store all the values of Z
ZDot = zeros(size(t)); % vector to store all the values of Z dot
Zsgn = zeros(size(t)); % vector to store all the values of the signs
QZvect = zeros(size(t)); % vector to store all the values of the Z thrust
Z(1) = coord(3); % initial condition
ZDot(1) = 0; %initial condition
Zsgn(1) = 1; %initial condition 
QZvect(1) = QZ*Zsgn(1);
tau_z = coord(3)/(2*sqrt((coord(3)*QZ)/m));


for i = 1:steps
    X(i+1)   = -0.5*NX * dt^2 * Xsgn(i) + XDot(i) * dt + X(i); % "-" because Q_thruster = -Q0*sgn(alpha)
    Xsgn(i+1)     =  sign(X(i) + tau_x * XDot(i)) ;	
    XDot(i+1)= -NX*dt*Xsgn(i+1) + XDot(i);
    QXvect(i+1) = QX*Xsgn(i+1);
    
    Y(i+1)   = -0.5*NY * dt^2 * Ysgn(i) + YDot(i) * dt + Y(i); % "-" because Q_thruster = -Q0*sgn(alpha)
    Ysgn(i+1)     =  sign(Y(i) + tau_y * YDot(i)) ;	
    YDot(i+1)= -NY*dt*Ysgn(i+1) + YDot(i);
    QYvect(i+1) = QY*Ysgn(i+1);

    Z(i+1)   = -0.5*NZ * dt^2 * Zsgn(i) + ZDot(i) * dt + Z(i); % "-" because Q_thruster = -Q0*sgn(alpha)
    Zsgn(i+1)     =  sign(Z(i) + tau_z * ZDot(i)) ;	
    ZDot(i+1)= -NZ*dt*Zsgn(i+1) + ZDot(i);
    QZvect(i+1) = QZ*Zsgn(i+1);
end 


%%Plots

% figure(1); clf;
% hold on
% % trajectory
% plot(X,XDot)
% plot(X,-1/tau_x*X)
% axis([0 200 min(XDot) max(XDot)])
% grid; xlabel('x [m]'); ylabel('v_x [m/sec]')
% pos = 50;
% txt = '-T_x';
% text(pos+10,-1/tau_x*pos,txt,'HorizontalAlignment','right', 'VerticalAlignment', 'bottom')
% txt = '+T_x';
% text(pos-10,-1/tau_x*pos,txt,'HorizontalAlignment','left' , 'VerticalAlignment', 'top')

% figure(2)
% subplot(3,3,1)
% plot(t,X)
% grid; xlabel('time (sec)'); ylabel('X (m)')
% axis([0 t(end) -200 200])
% title('Initial configuration') 
% 
% subplot(3,3,2)
% plot(t,XDot)
% grid; xlabel('time (sec)'); ylabel('X dot (m/s)')
% axis([0 t(end) min(XDot) max(XDot)])
% 
% subplot(3,3,3)
% plot(t,QXvect)
% grid; xlabel('time (sec)'); ylabel('Thrust (N)')
% axis([0 t(end) min(QXvect) max(QXvect)])
% 
% subplot(3,3,4)
% plot(t,Y)
% grid; xlabel('time (sec)'); ylabel('Y (m)')
% axis([0 t(end) -15 15])
% title('Initial configuration') 
% 
% subplot(3,3,5)
% plot(t,YDot)
% grid; xlabel('time (sec)'); ylabel('Y dot (m/s)')
% axis([0 t(end) min(YDot) max(YDot)])
% 
% subplot(3,3,6)
% plot(t,QYvect)
% grid; xlabel('time (sec)'); ylabel('Thrust (N)')
% axis([0 t(end) min(QYvect) max(QYvect)])
% 
% subplot(3,3,7)
% plot(t,Z)
% grid; xlabel('time (sec)'); ylabel('Z (m)')
% axis([0 t(end) -30 30])
% title('Initial configuration') 
% 
% subplot(3,3,8)
% plot(t,ZDot)
% grid; xlabel('time (sec)'); ylabel('Z dot (m/s)')
% axis([0 t(end) min(ZDot) max(ZDot)])
% 
% subplot(3,3,9)
% plot(t,QZvect)
% grid; xlabel('time (sec)'); ylabel('Thrust (N)')
% axis([0 t(end) min(QZvect) max(QZvect)])

% setling times for X Y Z
settlingBandX = coord_arriv(1);
settlingBandY = coord_arriv(2);
settlingBandZ = coord_arriv(3);
settlingBandXdot = speed_arriv(1);
settlingBandYdot = speed_arriv(1);
settlingBandZdot = speed_arriv(1);



function settlingTime = settlingtime(settlingBand, value, steadyStateValue, time)
    settlingTime = NaN;
    for t = length(time):-1:1
        if abs(value(t) - steadyStateValue) > settlingBand
            settlingTime = time(t);
            break;
        end
    end
end

settlingTimeX = settlingtime(settlingBandX,X, 0,t)
settlingTimeY = settlingtime(settlingBandY,Y, 0,t)
settlingTimeZ = settlingtime(settlingBandZ,Z, 0,t)
settlingTimeXdot = settlingtime(settlingBandXdot,XDot, 0,t)
settlingTimeYdot = settlingtime(settlingBandYdot,YDot, 0,t)
settlingTimeZdot = settlingtime(settlingBandZdot,ZDot, 0,t)

total_settling_time = max([settlingTimeX, settlingTimeY, settlingTimeZ,settlingTimeXdot,settlingTimeYdot,settlingTimeZdot])


%tank dimentions
%method were all thrusters are on all the time
mass_reacw = 20;

total_mass_flow_rate_x = (Thrust(1)*N_prop_X(1)/(Isp(1)*g0))+(Thrust(2)*N_prop_X(2)/(Isp(2)*g0))+(Thrust(3)*N_prop_X(3)/(Isp(3)*g0))+(Thrust(4)*N_prop_X(4)/(Isp(4)*g0))+(Thrust(5)*N_prop_X(5)/(Isp(5)*g0))+(Thrust(6)*N_prop_X(6)/(Isp(6)*g0));
mass_fuel_x = total_settling_time * total_mass_flow_rate_x
total_mass_flow_rate_y = (Thrust(1)*N_prop_Y(1)/(Isp(1)*g0))+(Thrust(2)*N_prop_Y(2)/(Isp(2)*g0))+(Thrust(3)*N_prop_Y(3)/(Isp(3)*g0))+(Thrust(4)*N_prop_Y(4)/(Isp(4)*g0))+(Thrust(5)*N_prop_Y(5)/(Isp(5)*g0))+(Thrust(6)*N_prop_Y(6)/(Isp(6)*g0));
mass_fuel_y = total_settling_time * total_mass_flow_rate_y;
total_mass_flow_rate_z = (Thrust(1)*N_prop_Z(1)/(Isp(1)*g0))+(Thrust(2)*N_prop_Z(2)/(Isp(2)*g0))+(Thrust(3)*N_prop_Z(3)/(Isp(3)*g0))+(Thrust(4)*N_prop_Z(4)/(Isp(4)*g0))+(Thrust(5)*N_prop_Z(5)/(Isp(5)*g0))+(Thrust(6)*N_prop_Z(6)/(Isp(6)*g0));
mass_fuel_z = total_settling_time * total_mass_flow_rate_z;

total_mass_flow_rate = total_mass_flow_rate_x + total_mass_flow_rate_y + total_mass_flow_rate_z;

mass_fuel = total_settling_time * total_mass_flow_rate

diameter = 2*(3/(4*pi)*mass_fuel/rho_fuel)^(1/3);
mass_tank = 4/3*pi*((diameter/2+thick_tank)^3-(diameter/2)^3)*rho_mat

mass_engines=0;
for i= 1 :length(N_prop_X)
    mass_engines = mass_engines +2*Mass_thruster(i)*(N_prop_X(i)+N_prop_Y(i)+N_prop_Z(i)) ;
end

mass_engines

total_mass_engines_system = mass_tank + mass_engines + mass_fuel
total_mass = total_mass_engines_system + mass_reacw;

figure(4);
plot3(X, Y, Z, '-o', 'LineWidth', 1, 'MarkerSize', 6, 'MarkerFaceColor', 'r');

% Add titles and labels
title('3D Trajectory Plot');
xlabel('X-axis');
ylabel('Y-axis');
zlabel('Z-axis');

% Add a grid
grid on;

% Add a legend (optional)
legend('Trajectory');





