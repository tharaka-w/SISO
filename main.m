%% ================================================================
%  Q1 SISO DESIGN (Hard SISO from proposal): u = Q1  -->  y = T2
%  Two-zone thermal RC model (states [T1;T2]), with disturbances Tout,qint,Q2dist
%
%  Controller (not just PID): start with Kp, then Lead + PI + Roll-off (loop shaping)
%  Outputs:
%   1) Closed-loop stability (poles, margins, Nyquist)
%   2) Time-domain performance (rise/settling/overshoot + band-entry checks)
%   3) Frequency-domain perf (loop gain, S/T/KS, noise vs disturbance, FFT)
%   4) Robustness (uncertainty + Monte Carlo; robuststab/ucover if available)
%
%  Save as: part1.m   and run
%  ================================================================
clear; close all; clc;

%% -------------------------
% 0) Time units
% -------------------------
min2sec = 60;
hr2sec  = 3600;

%% -------------------------
% 1) Nominal model (two-zone RC)
% -------------------------
% Nominal parameters
C1  = 3.0e6;        % J/K
C2  = 2.5e6;        % J/K
R1o = 0.010;        % K/W
R2o = 0.012;        % K/W
R12 = 0.020;        % K/W

% State x=[T1;T2], control u=Q1, output y=T2
a11 = -(1/(C1*R1o) + 1/(C1*R12));
a12 =  (1/(C1*R12));
a21 =  (1/(C2*R12));
a22 = -(1/(C2*R2o) + 1/(C2*R12));
A = [a11 a12;
     a21 a22];

B_Q1    = [1/C1; 0];                 % control input u=Q1
B_Tout  = [1/(C1*R1o); 1/(C2*R2o)];   % Tout disturbance
B_qint1 = [1/C1; 0];                 % internal gain zone1 (W)
B_qint2 = [0; 1/C2];                 % internal gain zone2 (W)
B_Q2    = [0; 1/C2];                 % Q2 treated as disturbance (W)

C = [0 1];     % y = T2
D = 0;

G   = ss(A, B_Q1,   C, D);   % plant from Q1 -> T2
Gt  = ss(A, B_Tout, C, 0);   % Tout -> T2
Gq1 = ss(A, B_qint1,C, 0);   % qint1 -> T2
Gq2 = ss(A, B_qint2,C, 0);   % qint2 -> T2
GQ2 = ss(A, B_Q2,   C, 0);   % Q2dist -> T2

disp("Nominal plant G(s): Q1 -> T2");
G

%% -------------------------
% 2) Design targets + initial crossover
% -------------------------
PM_des_deg = 55;      % target phase margin
GM_des_dB  = 6;       % target gain margin (dB)

% Initial crossover guess (building thermal is slow)
omega_c = 3e-3;       % rad/s (tune if needed)

%% -------------------------
% 3) Build controllers: Kp, Kp+lead+roll, PI+lead+roll (final)
% -------------------------
s = tf('s');

% robust magnitude at omega_c
magGc = abs(squeeze(freqresp(G, omega_c)));
if isempty(magGc) || ~isfinite(magGc) || magGc<=0
    error("Bad |G(jw_c)|. Check omega_c and plant definition.");
end
Kp0 = 1 / magGc;

% Kp only
Kp = Kp0;

% Margins for Kp-only loop
L0 = G*Kp;
[GM0, PM0, Wcg0, ~] = margin(L0);
if isempty(PM0) || isnan(PM0), PM0 = 0; end
if isempty(Wcg0) || isnan(Wcg0) || Wcg0<=0, Wcg0 = omega_c; end

fprintf("\n--- Kp only margins ---\n");
fprintf("GM=%.2f dB, PM=%.2f deg, w_gc=%.4g rad/s\n", 20*log10(GM0), PM0, Wcg0);

% Lead design to add phase margin
phi_need = max(0, PM_des_deg - PM0 + 8);   % +8 deg cushion
phi_max  = min(60, phi_need);

alpha = (1 - sind(phi_max)) / (1 + sind(phi_max));
Tlead = 1 / (omega_c * sqrt(alpha));
Klead = (Tlead*s + 1) / (alpha*Tlead*s + 1);

% PI to reduce steady-state error (zero a decade below crossover)
Ti = 10/omega_c;
Kpi = (Ti*s + 1) / (Ti*s);

% High-frequency roll-off to reduce noise amplification
omega_f = 10*omega_c;
Tf = 1/omega_f;
Kroll = 1/(Tf*s + 1);

K_lead_only = Kp0 * Klead * Kroll;
K_final     = Kp0 * Kpi   * Klead * Kroll;

controllers = {Kp, K_lead_only, K_final};
Knames      = {'Kp', 'Kp+Lead+Roll', 'PI+Lead+Roll (final)'};

%% -------------------------
% 4) Frequency-domain analysis: L, margins, S/T/KS, Nyquist
% -------------------------
w = logspace(-6, -1, 800);

% store summary metrics for reporting table
OS_arr   = nan(numel(controllers),1);
ESS_arr  = nan(numel(controllers),1);
tBand_arr= nan(numel(controllers),1);


for i = 1:numel(controllers)
    K = controllers{i};
    L = G*K;

    [GM, PM, Wcg, ~] = margin(L);
    GMdB = 20*log10(GM);

    fprintf("\n=== %s ===\n", Knames{i});
    fprintf("GM = %.2f dB, PM = %.2f deg, w_gc = %.4g rad/s\n", GMdB, PM, Wcg);

    figure('Name', sprintf('Bode L(s): %s', Knames{i}));
    margin(L); grid on;
    title(sprintf('Loop gain L(s)=G(s)K(s): %s', Knames{i}));

    figure('Name', sprintf('Nyquist: %s', Knames{i}));
    nyquist(L); grid on;
    title(sprintf('Nyquist of L(s): %s', Knames{i}));

    % Sensitivity functions
    S  = feedback(1, L);        % 1/(1+L)
    T  = feedback(L, 1);        % L/(1+L)
    KS = feedback(K, G);        % K/(1+KG)  (control sensitivity)

    figure('Name', sprintf('S and T: %s', Knames{i}));
    bodemag(S, T, w); grid on;
    legend('|S|','|T|','Location','best');
    title(sprintf('Sensitivity shaping: %s', Knames{i}));

    figure('Name', sprintf('KS: %s', Knames{i}));
    bodemag(KS, w); grid on;
    title(sprintf('|K/(1+KG)| (control sensitivity): %s', Knames{i}));

    % Delay robustness estimate: Tmax ~ PM(rad)/w_gc
    if ~isempty(Wcg) && isfinite(Wcg) && Wcg>0 && ~isempty(PM) && isfinite(PM)
        Tmax = (PM*pi/180)/Wcg;
        fprintf("Approx max pure delay before instability: Tmax=%.1f sec (%.2f min)\n", Tmax, Tmax/min2sec);
    end
end

%% -------------------------
% 5) Time-domain tests using closed-loop formulas (NO connect/sumblk needed)
%     y = T*r + S*y_d0 - T*n
%     u = (K/(1+KG))*(r - y_d0 - n)
%  where y_d0 = Gt*Tout + Gq1*qint1 + Gq2*qint2 + GQ2*Q2dist  (open-loop output disturbance)
% -------------------------

%% Test A: 1C setpoint tracking
t_end = 3*hr2sec;
dt    = 30;
t     = (0:dt:t_end)';

r = zeros(size(t));
r(t >= 10*min2sec) = 1.0;

Tout  = zeros(size(t));
qint1 = zeros(size(t));
qint2 = zeros(size(t));
Q2d   = zeros(size(t));

rng(1);
n = 0.05*randn(size(t));  % measurement noise (C)

for i = 1:numel(controllers)
    K = controllers{i};
    L = G*K;
    S = feedback(1, L);
    T = feedback(L, 1);
    Uover = feedback(K, G);   % K/(1+KG)

    % open-loop disturbance output contribution y_d0
    y_d0 = lsim(Gt,  Tout,  t) + ...
           lsim(Gq1, qint1, t) + ...
           lsim(Gq2, qint2, t) + ...
           lsim(GQ2, Q2d,   t);

    % output
    y = lsim(T, r, t) + lsim(S, y_d0, t) + lsim(-T, n, t);

    % control input
    u = lsim(Uover, (r - y_d0 - n), t);

    % step metrics (on T)
    info = stepinfo(T);
    fprintf("\n--- Tracking stepinfo(T) (%s) ---\n", Knames{i});
    disp(info);

    % spec-like checks
    e = y - r;
    t_enter_02 = enterStayTime(t, abs(e), 0.2);
    OS  = max(y) - 1.0;
    ess = abs(mean(e(max(1,end-20):end)));
    OS_arr(i)    = OS;
    ESS_arr(i)   = ess;        % <-- this is your SSE for stage i (including stage 1)
    tBand_arr(i) = t_enter_02;


    fprintf("Spec checks (%s):\n", Knames{i});
    fprintf("  Overshoot beyond final step = %.3f C (need <=0.5C)\n", OS);
    fprintf("  Steady-state |e| ~ %.3f C (need <=0.2C)\n", ess);
    if isfinite(t_enter_02)
        fprintf("  Enter+stay |e|<=0.2C at t=%.1f min (need <=30min)\n", t_enter_02/min2sec);
    else
        fprintf("  Did NOT enter+stay |e|<=0.2C within horizon\n");
    end

    figure('Name', sprintf('Tracking y: %s', Knames{i}));
    plot(t/min2sec, r, 'LineWidth',1.5); hold on;
    plot(t/min2sec, y, 'LineWidth',1.5);
    grid on; xlabel('Time (min)'); ylabel('Temp change (C)');
    title(sprintf('Tracking (r -> y=T2): %s', Knames{i}));
    legend('r','y','Location','best');

    figure('Name', sprintf('Control u=Q1: %s', Knames{i}));
    plot(t/min2sec, u, 'LineWidth',1.5); grid on;
    xlabel('Time (min)'); ylabel('Q1 (W)');
    title(sprintf('Control effort Q1: %s', Knames{i}));
end
fprintf('\n=== Tracking summary (for report table) ===\n');
for i = 1:numel(controllers)
    if isfinite(tBand_arr(i))
        tband_min = tBand_arr(i)/60;
    else
        tband_min = Inf;
    end
    fprintf('%s: Overshoot=%.3f C, SSE=%.4f C, enter+stay |e|<=0.2 at %.2f min\n', ...
        Knames{i}, OS_arr(i), ESS_arr(i), tband_min);
end

%% Test B: Disturbance rejection (Tout +5C step)
t_end = 3*hr2sec;
t     = (0:dt:t_end)';

r    = zeros(size(t));
Tout = zeros(size(t)); Tout(t >= 20*min2sec) = 5.0;
qint1 = zeros(size(t));
qint2 = zeros(size(t));
Q2d   = zeros(size(t));

rng(2);
n = 0.05*randn(size(t));

for i = 1:numel(controllers)
    K = controllers{i};
    L = G*K;
    S = feedback(1, L);
    T = feedback(L, 1);
    Uover = feedback(K, G);

    y_d0 = lsim(Gt,  Tout,  t) + ...
           lsim(Gq1, qint1, t) + ...
           lsim(Gq2, qint2, t) + ...
           lsim(GQ2, Q2d,   t);

    y = lsim(T, r, t) + lsim(S, y_d0, t) + lsim(-T, n, t);
    u = lsim(Uover, (r - y_d0 - n), t);

    e = y - r;

    maxDev = max(abs(e));
    idx45  = find(t >= (20*min2sec + 45*min2sec), 1, 'first');
    if isempty(idx45), idx45 = numel(t); end
    tailOK = all(abs(e(idx45:end)) <= 0.3 + 1e-9);

    fprintf("\n--- Weather disturbance checks (%s) ---\n", Knames{i});
    fprintf("  max |e| = %.3f C (need <=1C)\n", maxDev);
    fprintf("  |e|<=0.3C for all t>=45min after step? %d\n", tailOK);

    figure('Name', sprintf('Tout disturbance y: %s', Knames{i}));
    plot(t/min2sec, Tout, 'LineWidth',1.2); hold on;
    plot(t/min2sec, y, 'LineWidth',1.5);
    yline( 0.3,'--'); yline(-0.3,'--');
    yline( 1.0,':');  yline(-1.0,':');
    grid on; xlabel('Time (min)'); ylabel('C');
    title(sprintf('Disturbance rejection: Tout -> y (T2), %s', Knames{i}));
    legend('Tout step (C)','y deviation (C)','±0.3 band','Location','best');

    figure('Name', sprintf('Tout disturbance control u: %s', Knames{i}));
    plot(t/min2sec, u, 'LineWidth',1.2); grid on;
    xlabel('Time (min)'); ylabel('Q1 (W)');
    title(sprintf('Control effort under Tout step: %s', Knames{i}));
end

%% -------------------------
% 6) FFT demo: 24h scenario (noise is high-frequency; r/Tout are low-frequency)
% -------------------------
t_end = 24*hr2sec;
dtFFT = 60;                      % 1 minute
t24   = (0:dtFFT:t_end-dtFFT)';  % exact length
N     = numel(t24);
fs    = 1/dtFFT;                 % Hz

% Low-frequency reference schedule
r24 = zeros(N,1);
r24(t24 >=  6*hr2sec) = 0.5;
r24(t24 >= 12*hr2sec) = 1.0;
r24(t24 >= 18*hr2sec) = 0.2;

% Low-frequency Tout (diurnal)
Tout24 = 3*sin(2*pi*(1/(24*hr2sec))*t24);

% Internal gains / disturbances
qint124 = zeros(N,1);
qint224 = zeros(N,1);
qint224(t24 >=  8*hr2sec & t24 < 17*hr2sec) = 800;
qint124(t24 >= 10*hr2sec & t24 < 15*hr2sec) = 500;

Q2d24 = zeros(N,1);
Q2d24(t24 >= 14*hr2sec & t24 < 16*hr2sec) = 1200;

% High-frequency measurement noise
rng(3);
n24 = 0.10*randn(N,1);

% Use final controller for FFT demo
K = K_final;
L = G*K;
S = feedback(1, L);
T = feedback(L, 1);
Uover = feedback(K, G);

y_d0_24 = lsim(Gt,  Tout24, t24) + ...
          lsim(Gq1, qint124,t24) + ...
          lsim(Gq2, qint224,t24) + ...
          lsim(GQ2, Q2d24, t24);

y24 = lsim(T, r24, t24) + lsim(S, y_d0_24, t24) + lsim(-T, n24, t24);
u24 = lsim(Uover, (r24 - y_d0_24 - n24), t24);

figure('Name','24h signals (final controller)');
subplot(2,1,1);
plot(t24/hr2sec, r24,'LineWidth',1.2); hold on;
plot(t24/hr2sec, y24,'LineWidth',1.2);
grid on; xlabel('Time (h)'); ylabel('Temp change (C)');
legend('r','y'); title('24h tracking with disturbances');

subplot(2,1,2);
plot(t24/hr2sec, u24,'LineWidth',1.2);
grid on; xlabel('Time (h)'); ylabel('Q1 (W)');
title('Control effort Q1 (24h)');

% FFT magnitudes
[f, Rmag]    = simpleFFT(r24, fs);
[~, Ymag]    = simpleFFT(y24, fs);
[~, Nmag]    = simpleFFT(n24, fs);
[~, Toutmag] = simpleFFT(Tout24, fs);

figure('Name','FFT magnitudes (final controller)');
loglog(f, Rmag, 'LineWidth',1.2); hold on;
loglog(f, Ymag, 'LineWidth',1.2);
loglog(f, Nmag, 'LineWidth',1.2);
loglog(f, Toutmag, 'LineWidth',1.2);
grid on; xlabel('Frequency (Hz)'); ylabel('Magnitude');
legend('r (low-freq)','y','n (high-freq)','Tout (low-freq)','Location','best');
title('FFT: reference/disturbance low-frequency vs noise high-frequency');

%% -------------------------
% 7) Robustness: uncertain parameters + Monte Carlo
% -------------------------
hasRobust = (exist('ureal','file')==2) && (exist('robuststab','file')==2);

if hasRobust
    fprintf("\n=== Robustness (Robust Control Toolbox detected) ===\n");
    try
        C1u  = ureal('C1',  C1,  'Percentage', 20);
        C2u  = ureal('C2',  C2,  'Percentage', 20);
        R1ou = ureal('R1o', R1o, 'Percentage', 30);
        R2ou = ureal('R2o', R2o, 'Percentage', 30);
        R12u = ureal('R12', R12, 'Percentage', 50);

        a11u = -(1/(C1u*R1ou) + 1/(C1u*R12u));
        a12u =  (1/(C1u*R12u));
        a21u =  (1/(C2u*R12u));
        a22u = -(1/(C2u*R2ou) + 1/(C2u*R12u));
        Au = [a11u a12u; a21u a22u];

        Bu = [1/C1u; 0];
        Cu = [0 1];

        Gu  = uss(Au, Bu, Cu, 0);
        CLu = feedback(Gu*K_final, 1);

        RS = robuststab(CLu);
        disp(RS);

        % Multiplicative uncertainty fit (optional)
        if exist('ucover','file')==2
            Nsamp = 60;
            Gsamp = usample(Gu, Nsamp);
            [~, Wm] = ucover(Gsamp, G, 2, 'InputMult');

            Delta = ultidyn('Delta',[1 1]);
            Gmult = G * (1 + Wm*Delta);
            CLmult = feedback(Gmult*K_final, 1);
            RSmult = robuststab(CLmult);
            fprintf("\nRobuststab with multiplicative uncertainty model:\n");
            disp(RSmult);

            figure('Name','Multiplicative uncertainty weight Wm');
            bodemag(Wm, w); grid on; title('|Wm(jw)| for input-multiplicative uncertainty');
        end
    catch ME
        fprintf("Robust toolbox path exists but robustness block failed:\n%s\n", ME.message);
    end
else
    fprintf("\n=== Robust Control Toolbox NOT detected: skipping robuststab/ucover ===\n");
end

% Monte Carlo (always runs)
Ns = 300;
rng(4);

stableCount = 0;
PMs = nan(Ns,1);
GMs = nan(Ns,1);

for k = 1:Ns
    C1s  = C1  * (0.8 + 0.4*rand);
    C2s  = C2  * (0.8 + 0.4*rand);
    R1os = R1o * (0.7 + 0.6*rand);
    R2os = R2o * (0.7 + 0.6*rand);
    R12s = R12 * (0.7 + 0.8*rand);

    a11s = -(1/(C1s*R1os) + 1/(C1s*R12s));
    a12s =  (1/(C1s*R12s));
    a21s =  (1/(C2s*R12s));
    a22s = -(1/(C2s*R2os) + 1/(C2s*R12s));
    As = [a11s a12s; a21s a22s];

    Bs = [1/C1s; 0];
    Gs = ss(As, Bs, C, 0);

    CLs = feedback(Gs*K_final, 1);
    p = pole(CLs);
    isStable = all(real(p) < 0);
    stableCount = stableCount + isStable;

    [GMk, PMk] = margin(Gs*K_final);
    GMs(k) = 20*log10(GMk);
    PMs(k) = PMk;
end

fprintf("\nMonte-Carlo robust stability: %d/%d stable samples\n", stableCount, Ns);
fprintf("Monte-Carlo margins (final): median GM=%.2f dB, median PM=%.2f deg\n", ...
    median(GMs,'omitnan'), median(PMs,'omitnan'));

figure('Name','Monte-Carlo margins (final controller)');
subplot(2,1,1);
histogram(GMs, 30); grid on; xlabel('GM (dB)'); ylabel('count');
xline(GM_des_dB,'--'); title('Gain margin distribution');

subplot(2,1,2);
histogram(PMs, 30); grid on; xlabel('PM (deg)'); ylabel('count');
xline(PM_des_deg,'--'); title('Phase margin distribution');

%% ===================== Local helper functions =====================
function t_enter = enterStayTime(t, signalAbs, band)
% earliest time when signalAbs <= band for all remaining time
    t_enter = Inf;
    N = numel(t);
    for k = 1:N
        if all(signalAbs(k:end) <= band + 1e-12)
            t_enter = t(k);
            return;
        end
    end
end

function [f, mag] = simpleFFT(x, fs)
% one-sided FFT magnitude
    x = x(:);
    N = numel(x);
    X = fft(x - mean(x));
    X1 = X(1:floor(N/2)+1);
    mag = abs(X1)/N;
    f = (0:floor(N/2))' * (fs/N);
end
