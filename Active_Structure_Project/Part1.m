% Part 1 of the active structure project - Guillaume V. 2025

clear; close all; clc;
addpath(fullfile(pwd,'Utilities'))
addpath(fullfile(pwd,'Measurements'))

BodeOpts = bodeoptions;

set(groot, 'defaultTextInterpreter','latex');
set(groot, 'defaultAxesTickLabelInterpreter','latex');
set(groot, 'defaultLegendInterpreter','latex');
set(groot, 'defaultAxesFontSize',13.2);
set(groot,'defaultTextFontSize',10);
set(groot,'defaultLegendFontSize',10.8)
set(groot, 'defaultLineLineWidth',2)
function applyBodeStyle(h)
    opts = getoptions(h);

    % --- Global text style
    opts.Title.Interpreter  = 'latex';
    opts.Title.FontSize   = 13.2*1/0.9;
    opts.Title.String = '';


    opts.XLabel.Interpreter  = 'latex';
    opts.XLabel.FontSize  = 13.2*1/0.9;
    opts.xlim = [1e-3,1e2];
    opts.YLabel.Interpreter  = 'latex';
    opts.YLabel.FontSize  = 13.2*1/0.9;
    
    % Tick labels font

    opts.TickLabel.FontSize = 10.8*1/0.9;

    % --- Labels / units
    opts.FreqUnits = 'Hz';
    opts.MagUnits = 'dB';
    opts.PhaseUnits = 'deg';
    opts.XLabel.String  = "Frequency";
    opts.YLabel.String   = ["Magnitude" "Phase"] ;

    opts.InputLabels.Interpreter  = 'latex';
    opts.InputLabels.FontSize = 10.8*1/0.9;
    opts.OutputLabels.Interpreter  = 'latex';
    opts.OutputLabels.FontSize = 10.8*1/0.9;

    % --- Grid / lines
    opts.Grid = 'on';

    setoptions(h, opts);
end


%%%%% Variable setup %%%%%

fprintf('Theoretical plant \n')

m_v = 0.3; %kg
k_v = 0.8; %N/m
c_v = 4*10^(-2); %N/m/s
M = 26; %kg
k = 4500; %N/m
c = 8; %N/m/s

A = [0 1 0 0;
     -k_v/m_v -c_v/m_v k_v/m_v c_v/m_v;
     0 0 0 1;
     k_v/M c_v/M -(k+k_v)/M -(c+c_v)/M];

B = [0 0 0;
    0 0 0;
    0 0 0;
    k/M c/M 1/M];

C = -[1 0 -1 0;
    0 0 -1 0];

D = zeros([2,3]);

%% Define the state-space system %%

s = tf([1 0],1);

sys = ss(A, B, C, D);

eigenvalues = eig(sys);
eigenfrequencies = sqrt(real(eigenvalues).^2 + imag(eigenvalues).^2)/(2*pi);

disp(eigenfrequencies)


sys.InputName = {'$w$', '', '$f$'}; %ẇ
sys.OutputName = {'$x_v$','$x$'};

figure;
plt = bodeplot([sys(1,1)+s*sys(1,2) ,sys(1,3)]);
applyBodeStyle(plt);

%bode_latex({[sys(1,1)+s*sys(1,2) ,sys(1,3)]},{'Theoretical Plant'},'',0);


[b,a] = ss2tf(A,B,C,D,3);
G = tf(b(1,:),a);


%% Use of lead and lag controlers %%
fprintf('Design of the theoretical controlers \n')

% Design lead and lag controllers

leadController = zpk(-3.383*1e2, -92.35*1e2, 1);


lagController = zpk(-6.0*1e-2, -0.18*1e-2, 1e8); % Modulate the Gain of the controler with the last argument

C_total = leadController * lagController;
OPEN_compliance =  C_total * G;

% Gain and phase margin

[Gm, Pm, ~, ~] = margin(OPEN_compliance);

fprintf('Lead-lag Margins : Gain margin: %.2f   Phase margin: %.2f \n',20*log10(Gm),Pm);

figure('Position', [100 100 859 430]);

bode_latex({OPEN_compliance},{'Open loop Lead-Lag Controler'},'',1);
get(gcf, 'Position')
%xlim([1e-4 1e3]);

% Closed loop

CLOSED_LOOP = feedback(sys, C_total,3,1);

figure('Position', [100 100 859 430]);
bode_latex({sys(2,1)+s*sys(2,2),CLOSED_LOOP(2,1)+s*CLOSED_LOOP(2,2)},{'Theoretical plant','Lead-lag Transmissivity'},'',0);
%xlim([1e-4 1e3]);

%% H_infinity control %%

B1 = [0 0 0;
    0 0 0;
    0 0 0;
    k/M c/M 1/M];

B2 = [0;
    0;
    0;
    1/M];

C1 = -[1 0 -1 0];
C2 = -[1 0 -1 0];
D11 = zeros([1,3]);
D12 = zeros([1,1]);
D21 = zeros([1,3]);
D22 = zeros([1,1]);

% Define the state-space system for H_infinity control

P = ss(A, [B1 B2], [C1; C2], [D11 D12; D21 D22]) ;

[K, CLOSED_LOOP_HINF, gamma] = hinfsyn(P, 1, 1, 2*10e-4) ; % last argument to tune the hinfty controller :2*10e-2



[A_K,B_K,C_K,D_K,Ts] = ssdata(K);
[num,den] = ss2tf(A_K,B_K,C_K,D_K);

K_tf = tf(num,den)


OPEN_compliance_Hinf = -K_tf * G;


% Gain and phase margin
[GmHinf, PmHinf, WcgHinf, WcpHinf] = margin(OPEN_compliance_Hinf);

fprintf('H_infty margins : Gain Margin: %.2f   Phase margin: %.2f \n', 20*log10(GmHinf),PmHinf);

figure('Position', [100 100 859 430]);%('Position',[100 100 800 600]);
bode_latex({OPEN_compliance_Hinf},{'Open loop of $\mathrm{H{\infty}}$'},'',1);


CLOSED_LOOP_HINF = feedback(sys, K_tf, 3, 1);

figure('Position', [100 100 859 430]);%('Position',[100 100 800 600]);
bode_latex({sys(2,1) + s*sys(2,2),CLOSED_LOOP_HINF(2,1) + s*CLOSED_LOOP_HINF(2,2),CLOSED_LOOP(2,1) + s*CLOSED_LOOP(2,2)},{'Theoretical plant','$\mathrm{H{\infty}}$ Transmissivity','Lead-Lag Transmissivity'},'',0);
%xlim([1e-4 1e3]);

%%  PSD and noise  %%

set(groot, 'defaultAxesFontSize',1.5*13.2);
set(groot,'defaultTextFontSize',1.5*10);
set(groot,'defaultLegendFontSize',1.5*10.8);


fprintf('*** Power spectral density \n')
GND_PSD = load('GroundMotion (2).mat');
freq = GND_PSD.GroundMotion.Freq; 
PSD_GND = GND_PSD.GroundMotion.PSD_wX;

% Actuator noise

C = [1 0 -1 0;
     0 0 1 0];

N = length(freq); % Number of samples

PSD_A = (10^(-8))^2 * ones(N,1);

% Sensor Noise

PSD_S = (10^(-10))^2 * ones(N,1);

figure;%('Position',[100 100 800 600]);
loglog(freq ,sqrt(PSD_GND),freq, sqrt(PSD_A),freq, sqrt(PSD_S));
legend('Ground noise','Actuator noise','Sensor noise')
xlabel('Frequency (Hz)');
ylabel('ASD $\mathrm{(m.Hz^{-0.5})}$');
grid on;
%title('Power Spectral Density of Sensor Noise');


%% 1st method : Output power spectral density ( H infinity )

% Relative output transfert functions
[b,a]=ss2tf(A,B,C,D,1);
Pw_r = tf(b(1,:),a);
[b,a]=ss2tf(A,B,C,D,2);
Pwdot_r = tf(b(1,:),a)*tf([1 0],1);
[b,a]=ss2tf(A,B,C,D,3);
Pf_r = tf(b(1,:),a);

% Absolute output transfert functions
[b,a]=ss2tf(A,B,C,D,1);
Pw = tf(b(2,:),a);
[b,a]=ss2tf(A,B,C,D,2);
Pwdot = tf(b(2,:),a)*tf([1 0],1);
[b,a]=ss2tf(A,B,C,D,3);
Pf = tf(b(2,:),a);

T = tf(0.5,1);
B = tf(0.25,1);

% PSD_G_OPEN = abs(H_).*PSD_GND.^(1/2);

% Non control PSD

PSD_G_OFF = Pw + Pwdot;

% Closed loop PSD

PSD_1 = Pw + Pwdot - (Pf*T*B*K_tf) * (Pw_r + Pwdot_r)/(1 + Pf_r.*T.*B.*K_tf);
PSD_2 = - Pf*T + (Pf*T*B*K_tf) * (Pf_r.*T)/(1 + Pf_r.*T.*B.*K_tf);
PSD_3 = - Pf*T*B*K_tf + (Pf*T*B*K_tf) * (Pf_r.*T.*B.*K_tf)/(1 + Pf_r.*T.*B.*K_tf);

w = 2*pi*freq;
[H_PSD_OFF,~] = freqresp(PSD_G_OFF, w);
[H_PSD_1,~] = freqresp(PSD_1, w);
[H_PSD_2,~] = freqresp(PSD_2, w);
[H_PSD_3,~] = freqresp(PSD_3, w);


H_PSD_OFF = squeeze(H_PSD_OFF);
H_PSD_1 = squeeze(H_PSD_1);
H_PSD_2 = squeeze(H_PSD_2);
H_PSD_3 = squeeze(H_PSD_3);

figure;%('Position',[100 100 800 600]);
loglog(freq,[abs(H_PSD_1),abs(H_PSD_2),abs(H_PSD_3)]);
xlabel('Frequency (Hz)');
ylabel('Transfert functions on the PSDs (dB)');
legend('Ground','Actuator','Sensor')
%title('Transfert function with $H\infty$ controler');
grid on;

PSD_G_OFF = abs(H_PSD_OFF).^2.*PSD_GND;
PSD_G = abs(H_PSD_1).^2 .* PSD_GND;
PSD_Ac = abs(H_PSD_2).^2 .* PSD_A;
PSD_Sn = abs(H_PSD_3).^2 .* PSD_S;

PSD_TOT = PSD_G + PSD_Ac + PSD_Sn;

figure;%('Position',[100 100 800 600]);
loglog(freq, [sqrt(PSD_G_OFF),sqrt(PSD_G),sqrt(PSD_Ac),sqrt(PSD_Sn),sqrt(PSD_TOT)]);
xlabel('Frequency (Hz)');
ylabel('ASD $\mathrm{(m.Hz^{-0.5})}$');
%title('Power spectral density with $H\infty$ controler using theory');
%legend('Off-Control ASD','Ground ASD','Actuator ASD','Sensor ASD','Total ASD');
grid on;

%% 2nd method for PSD calculus (Noise state space system)

T_var = tf(0.5,1);
B_var = tf(0.25,1);

A = [0 1 0 0;
    -k_v/m_v -c_v/m_v k_v/m_v c_v/m_v;
    0 0 0 1;
    k_v/M c_v/M -(k+k_v)/M -(c+c_v)/M];
B = [0 0 0 0 0;
    0 0 0 0 0;
    0 0 0 0 0;
    k/M c/M 1/M -0.5/M 0];
C = [1 0 -1 0;
    0 0 1 0];
D = [0 0 0 0 1;
    0 0 0 0 0];
sys_aug = ss(A, B, C, D);


sys_augc = feedback(sys_aug,K_tf*B_var*T_var,3,1);
sys_augc.InputName = {'w', 'ẇ', 'f','n_a', 'n_s'}; %ẇ
sys_augc.OutputName = {'x_v','x'};

w = 2*pi*freq;           % rad/s
N = numel(w);

STResp  = freqresp(sys_aug , w);   % size: [2 x 5 x N]
STRespc = freqresp(sys_augc, w);

Sx_open  = zeros(N,1);
Sx_closed= zeros(N,1);

for p = 1:N
    jw = 1j*w(p);

    % ---- Ground contribution to x (output 2), using w and wdot inputs (1 and 2)
    Hx_open   = STResp(2,1,p)  + jw*STResp(2,2,p);
    Hx_closed = STRespc(2,1,p) + jw*STRespc(2,2,p);

    S_ground_open   = abs(Hx_open)^2   * PSD_GND(p);
    S_ground_closed = abs(Hx_closed)^2 * PSD_GND(p);

    % ---- Other independent noises (diagonal, no cross terms)
    % input 4: n_a
    S_na_open   = abs(STResp(2,4,p))^2  * PSD_A(p);
    S_na_closed = abs(STRespc(2,4,p))^2 * PSD_A(p);

    % input 5: n_s
    S_ns_open   = abs(STResp(2,5,p))^2  * PSD_S(p);
    S_ns_closed = abs(STRespc(2,5,p))^2 * PSD_S(p);

    % Total PSD of x
    Sx_open(p)   = S_ground_open   + S_na_open   + S_ns_open;
    Sx_closed(p) = S_ground_closed + S_na_closed + S_ns_closed;
end

figure;
loglog(freq, sqrt(Sx_closed), freq, sqrt(Sx_open));
xlabel('Frequency (Hz)');
ylabel('ASD ($\mathrm{m/Hz^{0.5}}$)');
legend('Closed Loop ASD','Open Loop ASD');
grid on;



% Output power spectral density ( Lead / Lag Control )

T = tf(0.5,1);
B = tf(0.25,1);

PSD_1 = Pw + Pwdot - (Pf*T*B*C_total) * (Pw_r+Pwdot_r)/(1+Pf_r.*T.*B.*C_total);
PSD_2 = - Pf*T + (Pf*T*B*C_total) * (Pf_r.*T)/(1+Pf_r.*T.*B.*C_total);
PSD_3 = - Pf*T*B*C_total + (Pf*T*B*C_total) * (Pf_r.*T.*B.*C_total)/(1+Pf_r.*T.*B.*C_total);

w = 2*pi*freq;
[H_PSD_1,~] = freqresp(PSD_1, w);
[H_PSD_2,~] = freqresp(PSD_2, w);
[H_PSD_3,~] = freqresp(PSD_3, linspace(2*pi*0.001, 2*pi*100, 10^5));

w = w/(2*pi);

H_PSD_1 = squeeze(H_PSD_1);
H_PSD_2 = squeeze(H_PSD_2);
H_PSD_3 = squeeze(H_PSD_3);

figure;%('Position',[100 100 800 600]);
loglog(w,[abs(H_PSD_1),abs(H_PSD_2),abs(H_PSD_3)])
xlabel('Frequency (Hz)');
ylabel('Transfert functions on the PSDs (dB)');
%title('Transfert function with Lead-Lag controler');
grid on;

PSD_G = abs(H_PSD_1).^2 .* PSD_GND;
PSD_Ac = abs(H_PSD_2).^2 .* PSD_A;
PSD_Sn = abs(H_PSD_3).^2 .* PSD_S;
PSD_TOT = PSD_G + PSD_Ac + PSD_Sn;

figure;
loglog(w, [sqrt(PSD_G_OFF), sqrt(PSD_G), sqrt(PSD_Ac), sqrt(PSD_Sn), sqrt(PSD_TOT)]);
xlabel('Frequency (Hz)');
ylabel('ASD $\mathrm{(m.Hz^{-0.5})}$');
%title('Power spectral density with Lead-Lag controler');
legend('Off-Control ASD','Ground ASD','Actuator ASD','Sensor ASD','Total ASD');
grid on;

set(groot, 'defaultAxesFontSize',13.2);
set(groot,'defaultTextFontSize',10);
set(groot,'defaultLegendFontSize',10.8);



%%  Experimental results  %%

fprintf("***Practical plant \n");


H_th = load('C:\Users\Guillaume\Downloads\TF_actVToVINS_fitted.mat');
num = H_th.TF_actVToVINS_fitted.Z;
num = cell2mat(num);
den = H_th.TF_actVToVINS_fitted.P;
den = cell2mat(den);
gain = H_th.TF_actVToVINS_fitted.K;

[b,a] = zp2tf(num,den,gain);    % Construct the transfer function from the zeros and poles
sys_prac = tf(b,a);

% Compare the theory and practical case

figure('Position', [100 100 859 430]);
bode_latex({sys(1,3),sys_prac},{'Theoretical plant','Practical plant'},'',0);

% Implementing the previous controlers on new plant


% Lowpass/ Highpass filter


LP = zpk([],-50*2*pi,(50*2*pi)^1);    
HP = zpk(0,-0.01*2*pi,1);
OPEN_LOOP_test_filter = sys_prac*C_total*LP*HP;
[Gmfilter, Pmfilter, Wcg, Wcp] = margin(OPEN_LOOP_test_filter);
CLOSED_LOOP_filter = feedback(sys_prac,C_total*LP*HP,1,1) ;

fprintf('Previous controler on parctical plant : Gain margin: %.2f   Phase margin: %.2f \n',20*log10(Gmfilter),Pmfilter);


OPEN_LOOP_test_filter_hinf = sys_prac*K_tf*LP*HP;
CLOSED_LOOP_filter_hinf = feedback(sys_prac,K_tf*LP*HP,1,1) ;


figure;
bode_latex({OPEN_LOOP_test_filter, OPEN_LOOP_test_filter_hinf},{'Open-loop lead-lag','Open-loop $\mathrm{H\infty}$'},'',0);

%%title('Bode Diagram with previous controlers on new plant (experimental)') ;



% Design using sisotool

H_filter = sys_prac*LP*HP;

%sisotool(H_filter);

%%%%% Design of new controlers %%%%%

fprintf('Practical Controler Implementation \n')

% lead lag controlers 
fprintf('Controlers practice \n')
leadController = zpk(-4.38, -324, 1);
lagController = zpk(-2.23, -0.0487, 5.6497e05); % Modulate the Gain of the controler with the last argument



C_total = leadController * lagController * LP * HP;


OPEN_LOOP_LDLG_filter = C_total * sys_prac;
[Gmfilter, Pmfilter, Wcg, Wcp] = margin(OPEN_LOOP_LDLG_filter);

fprintf('Lead-lag Margins : Gain margin: %.2f   Phase margin: %.2f \n',20*log10(Gmfilter),Pmfilter);
%OPEN_LOOP_HINF_filter = -K_tf_prac * sys_prac ;

CLOSED_LOOP_LDLG_filter = feedback(sys_prac,C_total,1,1);


% Plot theorical and practical control


Exp_DATA = open('Group9.fig');
lines = findall(Exp_DATA,'Type','line'); % line formating
set(lines, 'Linestyle', 'none', 'Marker', 'o','MarkerSize',1);

axs = findall(Exp_DATA, 'Type', 'axes');
axs = axs(~strcmp(get(axs,'Tag'),'legend'));
pos = vertcat(axs.Position);
[~,idx] = sortrows([-pos(:,2), pos(:,1)]);  % higher Y first, then lower X
axs = axs(idx);


axMag   = axs(1);   % first subplot
axPhase = axs(2);   % second subplot
[mag1,phase1,w1] = bode(sys_prac);
[mag2,phase2,w2] = bode(CLOSED_LOOP_LDLG_filter);
mag1   = squeeze(mag1);
phase1 = squeeze(phase1);
w1     = squeeze(w1)/(2*pi);
mag2   = squeeze(mag2);
phase2 = squeeze(phase2);
w2     = squeeze(w2)/(2*pi);


hold(axMag,'on');
loglog(axMag, w1, mag1,'DisplayName', 'Theoretical OL Compliance',Color=[0 0 0],LineStyle="--",LineWidth=1);hold on
loglog(axMag, w2, mag2,'DisplayName', 'Theoretical CL Compliance',Color=[0 0 0],LineStyle=":",LineWidth=1);
grid(axMag,'on');
% ylabel(axMag,'Magnitude (dB)');

hold(axPhase,'on');
semilogx(axPhase, w1, phase1,Color=[0 0 0],LineStyle="--", LineWidth=1); hold on
semilogx(axPhase, w2, phase2,Color=[0 0 0],linestyle=":",LineWidth=1);
grid(axPhase,'on');
% ylabel(axPhase,'Phase (deg)');
% xlabel(axPhase,'Frequency (rad/s)');
%'Bode Diagram with new contolers on new plant (experimental)'


figure('Position', [100 100 859 430]);
bode_latex({OPEN_LOOP_LDLG_filter},{'Open-loop lead-lag'},'',1);   %'Bode Diagram with new contolers on new plant (experimental)'



% % Save files 
% figs = findall(0,'Type','figure');
% figNums = arrayfun(@(f) f.Number, figs);
% [~, idx] = sort(figNums);
% figs_sorted = figs(idx);
% for k = 1:length(figs_sorted)
%     existingFile = sprintf('resultats_%d.pdf',k);
%     if isfile(existingFile)
%         delete(existingFile);
%     end
%     exportgraphics(figs_sorted(k), existingFile, 'Append', true);
% end