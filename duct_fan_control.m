% Duct fan flow control (speed-referenced) - PI vs feedforward PI vs LQR
% with integral action, plus an observer-based LQR and a pole-placement
% strawman.
%
% Design: tangent-linearised model about the operating point, discretised
% at the controller sample rate. Simulation: the nonlinear plant (w^2 aero
% load, Coulomb friction) under RK4, a 10 kHz discrete controller with input
% saturation, and sensor noise.
%
% Motor: FAULHABER 2342 S 024 CR, parameters from the series 2342...CR
% datasheet (edition 2026-03-23). Load: 80 mm axial impeller on the motor
% shaft. Flow is inferred from shaft speed by the fan affinity law at the
% nominal duct restriction - every controller here regulates speed-
% referenced flow, and restriction changes enter only as shaft-torque
% disturbances. See README, "What is actually being controlled".
%
% A. Guruprasad, June 2026. Revised December 2026.

clear; clc; close all;
diary off;  if isfile('results.txt'), delete('results.txt'); end
diary('results.txt');

%% Motor - Faulhaber 2342S024CR, 24 V
% datasheet: R 7.14 ohm, L 264 uH, kM 28.6 mNm/A, kn 334 rpm/V,
% rotor inertia 5.8 gcm^2, rated 20.5 mNm / 0.846 A / 5660 rpm
R  = 7.14;          L  = 264e-6;
Kt = 28.6e-3;       Ke = 60/(2*pi*334);     % 334 rpm/V -> V.s/rad
J_rot = 5.8e-7;
Vmax  = 24;         I_rated = 0.846;        I_stall = Vmax/R;

% Kt and Ke are the same constant in SI - if they disagree, one of the
% conversions above is wrong
assert(abs(Kt - Ke)/Kt < 0.01, 'Kt/Ke mismatch - unit conversion error');
fprintf('Kt = %.4f N.m/A vs Ke = %.4f V.s/rad  (agree to %.2f%%)\n', ...
        Kt, Ke, abs(Kt - Ke)/Kt*100);

%% Load - 80 mm axial impeller, direct drive. Nonlinear static map.
% impeller inertia from mass and radius: 20 g at 40 mm tip radius as a
% solid disc, J = 0.5*m*r^2. estimate, and a high one - real impellers
% carry most of their mass near the hub
m_imp = 0.020;  r_imp = 0.040;
J = J_rot + 0.5*m_imp*r_imp^2;

% operating point: 4000 rpm pushing 85 m^3/h through the nominal duct
w_op  = 4000*2*pi/60;
Q_op  = 85/3600;
K_out = Q_op/w_op;              % [m^3/s per rad/s]

% aero torque follows the fan law, tau = k_a*w^2, pinned to 8 mNm at w_op
% (~3.4 W shaft power, sane for an 80 mm fan at 4000 rpm). the 0.99 mNm
% datasheet friction torque is Coulomb, not viscous. estimates, not data.
k_a   = 8.0e-3/w_op^2;          % [N.m/(rad/s)^2]
tau_c = 0.99e-3;                % [N.m]

% stay inside the continuous ratings at the operating point
tau_ss = k_a*w_op^2 + tau_c;  I_ss = tau_ss/Kt;  V_ss = R*I_ss + Ke*w_op;
x_op   = [I_ss; w_op];
fprintf('operating point: %.1f mNm, %.3f A, %.2f V  (rated: 20.5 mNm, %.3f A, %d V)\n', ...
        tau_ss*1e3, I_ss, V_ss, I_rated, Vmax);
assert(tau_ss < 20.5e-3 && I_ss < I_rated && V_ss < Vmax, 'operating point exceeds ratings');

Q_target = 85;                  % [m^3/h] for display

%% Linear design model - TANGENT linearisation about the operating point
% x = [i; w], u = terminal voltage, y = flow [m^3/s]. the small-signal aero
% damping is the slope of k_a*w^2 at w_op, i.e. 2*k_a*w_op - twice the
% secant tau/w. Coulomb friction contributes no slope. everything
% model-based below works in deviations from (x_op, V_ss).
B_lin = 2*k_a*w_op;
A = [-R/L, -Ke/L; Kt/J, -B_lin/J];
B = [1/L; 0];
C = [0, K_out];

fprintf('open-loop poles: %s\n', poleStr(eig(A)));
fprintf('rank(ctrb) = %d, rank(obsv) = %d\n', rank(ctrb(A,B)), rank(obsv(A,C)));
fprintf('aero damping: tangent %.3e N.m.s (secant tau/w would be %.3e, %.0f%% low)\n', ...
        B_lin, tau_ss/w_op, (1 - (tau_ss/w_op)/B_lin)*100);

%% Controller sample time and plant integration step
% the electrical pole (~27 krad/s) is far above any sensible controller
% rate, so the controllers are designed in discrete time at Ts on the ZOH
% model rather than pretending to be continuous. the plant itself is
% integrated with RK4 at a finer substep, input held over each Ts.
Ts   = 1e-4;  nsub = 5;  dt = Ts/nsub;
sysd = c2d(ss(A,B,C,0), Ts, 'zoh');  Ad = sysd.A;  Bd = sysd.B;
assert(max(abs(eig(A)))*dt < 2.5, 'RK4 substep too coarse for the electrical pole');
fprintf('controller Ts = %.0e s (%d kHz); plant RK4 substep %.0e s\n', Ts, round(1e-3/Ts), dt);

%% LQR with integral state - deviation coordinates, discrete design
% xi = sum Ts*(Q_cmd - y), and the command enters through xi alone. the
% offset x_op only shifts the value xi has to hold, so xi must START at the
% steady state of the initial flow (see simulate). started at zero, the law
% heads for 85 m^3/h first, whatever was commanded.
Aa = [Ad, zeros(2,1); -Ts*C, 1];
Ba = [Bd; 0];
assert(rank(ctrb(Aa,Ba)) == 3, 'augmented pair not controllable - check C');

% Bryson weighting. i ~ O(1), w ~ O(400), xi ~ O(1e-5): Q = eye(3) lets
% speed dominate and leaves the integral state effectively unweighted
% (kept below as K_naive to show exactly that). Maxima:
%   max_i   3 A     transient excursion, stall is 3.36 A
%   max_w   40      ~10% of operating speed
%   max_xi  2.8e-5  ~1 m^3/h steady error corrected in ~0.1 s
%   max_u   9.8 V   what the 24 V rail leaves above the operating point
max_i = 3;  max_w = 40;  max_xi = 2.8e-5;  max_u = Vmax - V_ss;
Qw = diag([1/max_i^2, 1/max_w^2, 1/max_xi^2]);
Rw = 1/max_u^2;

K_lqr = dlqr(Aa, Ba, Qw, Rw);
p_lqr = log(eig(Aa - Ba*K_lqr))/Ts;           % s-plane equivalents
fprintf('K_lqr = [%.4f %.4f %.4e]\n', K_lqr);
fprintf('LQR closed-loop poles (s-equiv): %s\n', poleStr(p_lqr));

% the same law written as a PI. the current follows i = (u - Ke*w)/R with a
% 37 us time constant (L/R), under half a sample, so feeding it back only
% rescales the loop. what is left is a PI whose P term sees the flow but not
% the command
as_pi  = @(K) [(K(2) - K(1)*Ke/R)/K_out, -K(3)]/(1 + K(1)/R);
pi_lqr = as_pi(K_lqr);
fprintf('the LQR as a PI: Kp = %.0f V/(m^3/s), Ki = %.0f V/m^3\n', pi_lqr);

% the naive design, kept on purpose
K_naive = dlqr(Aa, Ba, eye(3), 1);
fprintf('LQR with Q = I as a PI: Kp = %.0f, Ki = %.2f; closed-loop poles (s-equiv): %s\n', ...
        as_pi(K_naive), poleStr(log(eig(Aa - Ba*K_naive))/Ts));

%% Luenberger observer - estimates current from the flow measurement
% (A,C) is observable, so full state feedback does not require a current
% sensor. discrete observer in deviation coordinates, driven by the
% DELIVERED input and the flow measurement only - it is given no knowledge
% of the load disturbance. the electrical mode is left where the plant
% puts it (moving a 27 krad/s pole through a speed measurement costs
% enormous gain and buys nothing); only the mechanical-estimate pole is a
% design choice, and it is a speed/noise tradeoff - see the sweep below.
p_el  = min(real(eig(A)));
p_obs = [-2000, p_el];
L_obs = place(Ad', C', exp(p_obs*Ts))';
fprintf('observer poles (s-equiv): %s ; L_obs = [%.3e %.3e]\n', ...
        poleStr(log(eig(Ad - L_obs*C))/Ts), L_obs);

%% Pole placement with static prefilter - the no-integrator strawman
% poles taken from the LQR's own closed loop (fastest real part, dominant
% real part), u = V_ss - K_pp*dx + G_pp*(Q_cmd - Q_op) with G_pp inverting
% the nominal DC gain. exact on the nominal plant; no mechanism to notice
% the plant changed, so any load deviation becomes a permanent offset.
pr   = sort(real(p_lqr));
p_pp = [pr(1), pr(3)];
K_pp = place(Ad, Bd, exp(p_pp*Ts));
G_pp = 1/(C/(eye(2) - Ad + Bd*K_pp)*Bd);
fprintf('K_pp = [%.4f %.4f] at poles %s ; G_pp = %.4e\n', K_pp, poleStr(p_pp), G_pp);

%% PI design - analytic, from the reduced first-order plant
% Timescale separation (electrical pole ~3000x faster than mechanical)
% justifies di/dt -> 0, giving P(s) = kdc/(tau*s + 1) with the back-EMF
% damping Kt*Ke/R folded into the effective friction. PI then yields an
% exactly second-order closed loop:
%     Kp = (2*zeta*wn*tau - 1)/kdc
%     Ki = wn^2*tau/kdc
% The PI zero at -Ki/Kp lands next to the slow closed-loop pole, so the
% linear response is effectively first order at the fast pole. This
% ignores input saturation, which binds hard during startup - the small-
% step scenario is where the design actually gets tested.
B_eff = B_lin + Kt*Ke/R;
tau_m = J/B_eff;
kdc   = K_out*Kt/(R*B_eff);

zeta_d = 1.50;  wn_d = 20.9;   % deliberately overdamped baseline
Kp = (2*zeta_d*wn_d*tau_m - 1)/kdc;
Ki = wn_d^2*tau_m/kdc;
p_pi = roots([1, 2*zeta_d*wn_d, wn_d^2]);
fprintf('PI design: tau_m = %.4f s, kdc = %.3e; zeta = %.2f, wn = %.1f -> Kp = %.0f V/(m^3/s), Ki = %.0f V/m^3\n', ...
        tau_m, kdc, zeta_d, wn_d, Kp, Ki);
fprintf('   closed-loop poles %s, PI zero at %.2f (near-cancellation of the slow pole)\n', ...
        poleStr(p_pi), -Ki/Kp);

alpha_ff = 0.6;     % share of the commanded-flow voltage fed forward, from the
                    % sweep below: more is faster, until overshoot nears 5%

%% Loop margins - the discrete loops as implemented, broken at the plant input
Aobs  = [Ad - L_obs*C - Bd*K_lqr(1:2), -Bd*K_lqr(3); 0 0 1];   % flow in, -u out
loops = {'PI',             tf([Kp, Ki*Ts - Kp], [1, -1], Ts)*sysd; ...
         'LQR',            ss(Aa, Ba, K_lqr, 0, Ts); ...
         'LQR + observer', ss(Aobs, [L_obs; -Ts], K_lqr, 0, Ts)*sysd};
for k = 1:3
    [gm, pm, ~, wc] = margin(loops{k,2});
    fprintf('%-14s loop: GM %.1f dB, PM %.1f deg, crossover %.1f rad/s\n', loops{k,1}, 20*log10(gm), pm, wc);
end

%% Sensor noise - white at the sample rate
sig_y = 0.25/3600;   % flow sensor, 1-sigma [m^3/s]: 0.25 m^3/h, 0.3% of setpoint
sig_i = 0.010;       % current sensor, 1-sigma [A]: full-state designs only
fprintf('sensor noise: flow %.2f m^3/h, current %.0f mA (1-sigma, white at Ts)\n', sig_y*3600, sig_i*1e3);

%% Plant (truth) and model (what the controllers know)
P = struct('R',R,'L',L,'Kt',Kt,'Ke',Ke,'J',J,'k_a',k_a,'tau_c',tau_c,'Vmax',Vmax,'I_lim',Inf);
M = struct('Ad',Ad,'Bd',Bd,'x_op',x_op,'V_ss',V_ss,'Q_op',Q_op,'K_out',K_out, ...
           'R',R,'Kt',Kt,'Ke',Ke,'k_a',k_a,'tau_c',tau_c,'Ts',Ts,'nsub',nsub, ...
           'sig_y',sig_y,'sig_i',sig_i);

ctl = { mkCtrl('PI',  'Standard PI',            'Kp',Kp,'Ki',Ki), ...
        mkCtrl('PI',  'Feedforward PI',         'Kp',Kp,'Ki',Ki,'alpha',alpha_ff,'ffs',1), ...
        mkCtrl('LQR', 'LQR (Bryson)',           'K',K_lqr), ...
        mkCtrl('PI',  'PI at the LQR gains',    'Kp',pi_lqr(1),'Ki',pi_lqr(2),'b',0), ...
        mkCtrl('OBS', 'LQR + observer',         'K',K_lqr,'L',L_obs), ...
        mkCtrl('PP',  'Pole place + prefilter', 'K',K_pp,'G',G_pp) };
nc     = numel(ctl);
labels = cellfun(@(c) c.label, ctl, 'UniformOutput', false);

%% Scenarios
% 1. small step 80 -> 85 m^3/h from the settled 80 state: this is where the
%    linear designs are actually compared
% 2. startup from rest to 85: a saturation study - every controller sits
%    on the 24 V rail at stall current, and differs only in how it leaves
% 3. filter clogging: +4 mNm shaft-torque step at t = 1.5 s, held to 2.75 s
% 4. gusty inlet: continuously varying torque - persistent excitation
Q_small = 80;  t_step = 0.2;
sc = cell(1,4);

sc{1} = mkScen('Small step 80 -> 85', 1.0, Ts, Q_op);
sc{1}.Q_cmd(sc{1}.t < t_step) = Q_small/3600;
sc{1}.x0 = equilibrium(Q_small/3600, M);

sc{2} = mkScen('Startup (nominal load)', 1.5, Ts, Q_op);

sc{3} = mkScen('Filter clogging', 3.0, Ts, Q_op);
t_dist = [1.5 2.75];
sc{3}.tau_d(sc{3}.t > t_dist(1) & sc{3}.t < t_dist(2)) = 4e-3;

sc{4} = mkScen('Gusty inlet', 4.0, Ts, Q_op);
rng(1);
gust_lp = Ts/0.05;      % 50 ms first-order filter on the gust noise
g = filter(gust_lp, [1, -(1-gust_lp)], randn(1, sc{4}.N));
sc{4}.tau_d = 1.5e-3*sin(3*sc{4}.t) + 6e-4*(g/std(g));

ns = numel(sc);

%% Run
Y = cell(ns, nc);
for s = 1:ns
    for c = 1:nc
        Y{s,c} = simulate(P, M, ctl{c}, sc{s});
    end
end

%% Metrics - computed on the TRUE flow; the controllers only ever see the
% noisy measurement. u-std is the actuator jitter in steady state, the cost
% of a controller's noise sensitivity.

% 1. small step
fprintf('\n--- %s ---  (rise 10-90%%, OS and settling to 5%%, all relative to the step)\n', sc{1}.name);
fprintf('%-22s %8s %8s %8s %8s %8s %8s\n', 'ctrl','rise','OS[%]','settle','peak u','peak i','u-std');
for c = 1:nc
    o = Y{1,c};  [tr, os, ts, un] = stepMetrics(o, t_step, Q_small, Q_target);
    fprintf('%-22s %8.4f %8.2f %8.4f %8.1f %8.2f %8.3f\n', labels{c}, tr, os, ts, max(o.u), max(o.i), un);
end

% 2. startup: the saturation study - report what the rail did
fprintf('\n--- %s ---  (rise 10-90%%, settle to 2%%, SS = mean of last 0.5 s)\n', sc{2}.name);
fprintf('%-22s %8s %8s %8s %8s %8s %8s\n', 'ctrl','rise','OS[%]','settle','ss','peak i','rail[s]');
for c = 1:nc
    o = Y{2,c};
    fprintf('%-22s %8.3f %8.2f %8.3f %8.2f %8.2f %8.3f\n', labels{c}, ...
            riseTime(o.y, o.t, 0, Q_target), max(0, max(o.y)/Q_target - 1)*100, ...
            settleTime(o.y, o.t, Q_target, 0.02*Q_target), mean(o.y(o.t > 1)), ...
            max(o.i), max([0, o.t(o.u >= Vmax - 1e-9)]));
end
o = simulate(P, M, mkCtrl('LQR', 'LQR (Q = I)', 'K',K_naive), sc{2});
ss_naive = mean(o.y(o.t > 1));
fprintf('LQR with Q = I: ss %.2f m^3/h\n', ss_naive);

% 3. load step: SS is measured WHILE the load is on, so a permanent offset
% shows up where it belongs
fprintf('\n--- %s ---  (+4 mNm step: largest drop, largest rise, back within 0.5%%, SS = mean over the last 0.5 s of load)\n', sc{3}.name);
fprintf('%-22s %8s %8s %10s %14s\n', 'ctrl','dip[%]','rise[%]','rec[0.5%]','ss under load');
i_load  = sc{3}.t >= t_dist(2) - 0.5 & sc{3}.t < t_dist(2);
ss_load = zeros(1,nc);
for c = 1:nc
    o = Y{3,c};  ss_load(c) = mean(o.y(i_load));
    [d, rec, up] = dipMetrics(o.y, o.t, Q_target, t_dist, 0.005);
    fprintf('%-22s %8.2f %8.2f %10.3f %14.3f\n', labels{c}, d, up, rec, ss_load(c));
end

% 4. gust: tracking error statistics once the startup transient is over
fprintf('\n--- %s ---  (t > 1 s)\n', sc{4}.name);
fprintf('%-22s %10s %10s %8s\n', 'ctrl','RMS err','max |err|','u-std');
for c = 1:nc
    o = Y{4,c};  m = o.t > 1;  err = o.y(m) - Q_target;
    fprintf('%-22s %10.3f %10.3f %8.3f\n', labels{c}, rms(err), max(abs(err)), std(o.u(m)));
end

%% Integration check - results should not move with the substep
M2 = M;  M2.nsub = 4*nsub;
o  = simulate(P, M2, ctl{3}, sc{2});
fprintf('\nsubstep check (LQR, startup): a 4x finer step moves the flow by at most %.1e m^3/h\n', ...
        max(abs(o.y - Y{2,3}.y)));

%% Other setpoints - everything is designed at 85, so check it elsewhere too
Q_set = [20 40 60 85 110];
os_set = zeros(nc, numel(Q_set));  ts_set = os_set;
fprintf('\nStartup to other setpoints [m^3/h]:\n%-22s %s | %s\n', '', ...
        'overshoot [%]                     ', 'settle to 2% [s]');
fprintf('%-22s%s |%s\n', 'ctrl', sprintf(' %6d', Q_set), sprintf(' %6d', Q_set));
for c = 1:nc
    for k = 1:numel(Q_set)
        o = simulate(P, M, ctl{c}, mkScen('', 1.5, Ts, Q_set(k)/3600));
        os_set(c,k) = max(0, max(o.y)/Q_set(k) - 1)*100;
        ts_set(c,k) = settleTime(o.y, o.t, Q_set(k), 0.02*Q_set(k));
    end
    fprintf('%-22s%s |%s\n', labels{c}, sprintf(' %6.1f', os_set(c,:)), sprintf(' %6.3f', ts_set(c,:)));
end

%% Repeatability - the dips are small, so repeat them with other sensor noise
n_seed = 20;  dips = zeros(n_seed, nc);
for n = 1:n_seed
    s3 = sc{3};  s3.seed = n;
    for c = 1:nc
        o = simulate(P, M, ctl{c}, s3);
        dips(n,c) = dipMetrics(o.y, o.t, Q_target, t_dist, 0.005);
    end
end
fprintf('\nLoad-step dip over %d noise seeds [%%]:\n%-22s %8s %8s\n', n_seed, 'ctrl','mean','std');
for c = 1:nc, fprintf('%-22s %8.3f %8.3f\n', labels{c}, mean(dips(:,c)), std(dips(:,c))); end

%% Where the actuator noise comes from, and what the observer does about it
% silence one sensor at a time, then give the PI a plain low-pass filter at
% the observer's own bandwidth
Mi = M;  Mi.sig_i = 0;  My = M;  My.sig_y = 0;
f1 = ctl{1};  f1.lpf = -p_obs(1);  f4 = ctl{4};  f4.lpf = -p_obs(1);
runs = {'LQR, both sensors noisy',      ctl{3}, M;  ...
        'LQR, perfect current sensor',  ctl{3}, Mi; ...
        'LQR, perfect flow sensor',     ctl{3}, My; ...
        'LQR + observer',               ctl{5}, M;  ...
        'PI at the LQR gains + filter', f4,     M;  ...
        'Standard PI + filter',         f1,     M};
fprintf('\nActuator noise at 85 m^3/h (filter = %.0f rad/s low-pass on the flow signal):\n%-30s %8s %8s\n', ...
        f1.lpf, '', 'u-std','dip[%]');
u_std = zeros(1, size(runs,1));
for k = 1:numel(u_std)
    o = simulate(P, runs{k,3}, runs{k,2}, sc{3});
    u_std(k) = std(o.u(o.t > 1 & o.t < t_dist(1)));
    fprintf('%-30s %8.3f %8.2f\n', runs{k,1}, u_std(k), dipMetrics(o.y, o.t, Q_target, t_dist, 0.005));
end
o = Y{2,5};  m = o.t > 1;
fprintf('observer error, rms: current %.1f mA (sensor noise %.0f), speed %.2f rad/s (sensor noise %.2f)\n', ...
        rms(o.i(m) - o.xhat(1,m))*1e3, sig_i*1e3, rms(o.y(m)/3600/K_out - o.xhat(2,m)), sig_y/K_out);

%% Feedforward sensitivity to load-measurement error
% the feedforward sees tau*(1+eps) while the plant sees tau
fprintf('\nFF load-measurement error (filter clogging, eps = 0 is the table above):\n%8s %8s %8s %10s\n', ...
        'eps','dip[%]','rise[%]','rec[0.5%]');
eps_ff = [-0.2 0.2];  Yff = cell(1,2);  err_ff = zeros(1,2);
for k = 1:2
    cf = ctl{2};  cf.ffs = 1 + eps_ff(k);
    Yff{k} = simulate(P, M, cf, sc{3});
    [d, rec, up] = dipMetrics(Yff{k}.y, Yff{k}.t, Q_target, t_dist, 0.005);
    fprintf('%8.2f %8.3f %8.3f %10.3f\n', eps_ff(k), d, up, rec);
    err_ff(k) = max(d, up);
end

%% PI gain grid - small step for the linear design, load step for rejection
fprintf('\nPI gain grid (small step 80 -> 85 | filter clogging):\n%8s %9s %8s %8s %8s %8s | %8s %10s\n', ...
        'Kp','Ki','rise','OS[%]','settle','u-std','dip[%]','rec[0.5%]');
for Kp_t = [2000 4000 8000]
    for ratio = [4 8 16]
        cg = mkCtrl('PI', 'grid', 'Kp', Kp_t, 'Ki', Kp_t*ratio);
        [tr, os, ts, ug] = stepMetrics(simulate(P, M, cg, sc{1}), t_step, Q_small, Q_target);
        o = simulate(P, M, cg, sc{3});
        [d, rec] = dipMetrics(o.y, o.t, Q_target, t_dist, 0.005);
        fprintf('%8d %9d %8.4f %8.2f %8.4f %8.3f | %8.2f %10.3f\n', Kp_t, Kp_t*ratio, tr, os, ts, ug, d, rec);
    end
end

%% Parameter sensitivity - J and k_a at +/-50%, controllers held fixed
% the plant is perturbed; every controller (and the observer's model)
% keeps the nominal design. rise from the pre-disturbance window, dip from
% the +4 mNm step.
fprintf('\nSensitivity corners (controllers at nominal design, load step):\n');
fprintf('%6s %6s | %7s %7s %7s %7s | %7s %7s %7s %7s\n', 'J','k_a', ...
        'PI','FF','LQR','OBS', 'PI','FF','LQR','OBS');
fprintf('%13s | %31s | %31s\n', '', 'rise [s]', 'dip [%]');
cidx = [1 2 3 5];
for fJ = [0.5 1.5]
    for fK = [0.5 1.5]
        Pc = P;  Pc.J = J*fJ;  Pc.k_a = k_a*fK;
        rr = zeros(1,4);  dd = zeros(1,4);
        for m = 1:4
            o = simulate(Pc, M, ctl{cidx(m)}, sc{3});
            ipre  = o.t < t_dist(1);
            rr(m) = riseTime(o.y(ipre), o.t(ipre), 0, Q_target);
            dd(m) = dipMetrics(o.y, o.t, Q_target, t_dist, 0.005);
        end
        fprintf('%6.2f %6.2f | %7.3f %7.3f %7.3f %7.3f | %7.3f %7.3f %7.3f %7.3f\n', fJ, fK, rr, dd);
    end
end

%% Observer pole placement sweep - speed against noise
% the electrical pole stays at the plant's; the mechanical-estimate pole is
% swept. the last entry slows the electrical mode as well, to show what
% that costs.
fprintf('\nObserver pole placement (filter clogging):\n%22s %8s %10s %8s\n', ...
        'poles (s-equiv)','dip[%]','rec[0.5%]','u-std');
for pd = {[-500 p_el], [-2000 p_el], [-8000 p_el], [-20000 p_el], [-2000 -20000]}
    co = ctl{5};  co.L = place(Ad', C', exp(pd{1}*Ts))';
    o  = simulate(P, M, co, sc{3});
    [d, rec] = dipMetrics(o.y, o.t, Q_target, t_dist, 0.005);
    fprintf('%10.0f %11.0f %8.3f %10.3f %8.3f\n', pd{1}, d, rec, std(o.u(o.t > 1 & o.t < t_dist(1))));
end

%% Drive current limit - startup again with the current held to twice the rating
Plim = P;  Plim.I_lim = 2*I_rated;
fprintf('\nStartup with a %.2f A drive limit:\n%-22s %8s %8s %8s\n', Plim.I_lim, 'ctrl','rise','settle','peak i');
for c = 1:nc
    o = simulate(Plim, M, ctl{c}, sc{2});
    fprintf('%-22s %8.3f %8.3f %8.2f\n', labels{c}, riseTime(o.y, o.t, 0, Q_target), ...
            settleTime(o.y, o.t, Q_target, 0.02*Q_target), max(o.i));
end

%% Feedforward share sweep (small step)
a = 0:0.1:1;  tr = zeros(size(a));  os = tr;  ts = tr;
for k = 1:numel(a)
    ca = ctl{2};  ca.alpha = a(k);
    [tr(k), os(k), ts(k)] = stepMetrics(simulate(P, M, ca, sc{1}), t_step, Q_small, Q_target);
end
fprintf('\nFeedforward share (small step):\n%8s %8s %8s %8s\n', 'alpha','rise','OS[%]','settle');
fprintf('%8.2f %8.4f %8.2f %8.4f\n', [a; tr; os; ts]);

%% Self-check - the claims the README rests on; a change that breaks one stops here
d_pi = max(cellfun(@(p, q) max(abs(p.y - q.y)), Y(:,3), Y(:,4)));
d_obs = max(abs(Y{1,3}.y - Y{1,5}.y));
assert(d_pi < 0.05, 'the LQR and the PI at its gains no longer match');
assert(d_obs < 0.05, 'the observer version no longer steps like the LQR');
assert(all(dips(:,2) < dips(:,3) & dips(:,3) < dips(:,1)), 'dip order FF < LQR < PI broken');
assert(max(err_ff) < min(dips(:,3)), 'feedforward with a 20% load error no longer beats the LQR');
assert(u_std(2) > 0.98*u_std(1) && u_std(4) < 0.5*u_std(1) && abs(u_std(5)/u_std(4) - 1) < 0.1, 'noise claims broken');
assert(all(abs(ss_load(1:5) - Q_target) < 0.02) && ss_load(6) < Q_target - 0.5, 'offset under load changed');
assert(all(os_set(3,:) < 3) && all(isfinite(ts_set(3,:))), 'the LQR no longer follows every setpoint');
assert(ss_naive < 1, 'the LQR with Q = I starts now');
fprintf(['\nself-check passed: against the LQR, the PI at its gains stays within %.3f m^3/h in all\n' ...
         'four scenarios and the observer version within %.3f m^3/h on the small step\n'], d_pi, d_obs);
diary off

%% Plots
if ~exist('figs','dir'), mkdir('figs'); end
% the PI at the LQR gains is dotted over the LQR because the two coincide; the
% voltage panels leave it out
sty  = {{'Color','#257de0'}, {'Color','#f47230'}, {'Color','#00b894','LineWidth',3}, ...
        {'Color','k','LineStyle',':'}, {'Color','#6a4ce2','LineStyle','--'}, {'Color','#777777','LineStyle','-.'}};
volt = [3 1 2 6 5];      % noisiest first, so the quiet ones stay visible

% startup and the load-step dip
f = newFig(1100, 420);
subplot(1,2,1); hold on; grid on;
for c = 1:nc, plot(Y{2,c}.t, Y{2,c}.y, 'LineWidth',1.4, sty{c}{:}); end
yline(Q_target,'k:','Target');
xlim([0 0.4]); ylim([0 100]); ylabel('Flow [m^3/h]'); xlabel('Time [s]');
title('Startup (nominal load)'); legend(labels,'Location','SouthEast');
subplot(1,2,2); hold on; grid on;
for c = 1:nc, plot(Y{3,c}.t, Y{3,c}.y, 'LineWidth',1.4, sty{c}{:}); end
yline(Q_target,'k:');
xlim([1.4 2]); ylim([84 85.3]);
ylabel('Flow [m^3/h]'); xlabel('Time [s]'); title('Load step at t = 1.5 s (zoom)');
saveFig(f, 'zoom.png');

% load step and gust, each next to the disturbance that causes it
f = newFig(1100, 640);  tiledlayout(2, 2, 'TileSpacing','compact', 'Padding','compact');
h = gobjects(1, nc);
for s = 3:4
    span = [1 sc{s}.t(end)];
    nexttile; hold on; grid on;
    for c = 1:nc, h(c) = plot(Y{s,c}.t, Y{s,c}.y, 'LineWidth',1.4, sty{c}{:}); end
    yline(Q_target,'k:');
    xlim(span); ylim([84 86]); ylabel('Flow [m^3/h]'); xlabel('Time [s]'); title(sc{s}.name);
    nexttile;
    area(sc{s}.t, sc{s}.tau_d*1e3, 'FaceColor', [.85 .85 .85]); grid on;
    xlim(span); ylim([-4 5]); ylabel('\tau_d [mNm]'); xlabel('Time [s]'); title('Load disturbance');
end
lg = legend(h, labels, 'NumColumns',nc);  lg.Layout.Tile = 'south';
saveFig(f, 'comparison.png');

% small-signal step: the linear comparison, with the control effort
f = newFig(1100, 620);
subplot(2,1,1); hold on; grid on;
for c = 1:nc, plot(Y{1,c}.t, Y{1,c}.y, 'LineWidth',1.4, sty{c}{:}); end
plot(Y{1,1}.t, Y{1,1}.Q_cmd, 'k-', 'LineWidth',0.8);
xlim([0.18 0.4]); ylim([79.5 86]); ylabel('Flow [m^3/h]');
title('Small step 80 \rightarrow 85 m^3/h from the settled state (no saturation)');
legend([labels, {'Command'}],'Location','SouthEast');
subplot(2,1,2); hold on; grid on;
for c = volt, plot(Y{1,c}.t, Y{1,c}.u, sty{c}{:}, 'LineWidth',1); end
xlim([0.18 0.4]); ylabel('u [V]'); xlabel('Time [s]');
saveFig(f, 'smallstep.png');

% control effort during startup: the rail and the current it draws
f = newFig(1100, 620);
subplot(2,1,1); hold on; grid on;
for c = volt, plot(Y{2,c}.t, Y{2,c}.u, sty{c}{:}, 'LineWidth',1); end
yline(V_ss,'k:','V_{ss}','LabelHorizontalAlignment','left');
xlim([0 0.3]); ylim([0 26]); ylabel('u [V]'); title('Startup: terminal voltage and armature current');
subplot(2,1,2); hold on; grid on;
for c = volt, plot(Y{2,c}.t, Y{2,c}.i, sty{c}{:}, 'LineWidth',1); end
yline(I_rated,'k:','rated'); yline(I_stall,'k--','stall');
xlim([0 0.3]); ylim([0 3.6]); ylabel('i [A]'); xlabel('Time [s]');
legend(labels(volt),'Location','East');
saveFig(f, 'effort.png');

% feedforward measurement error vs the feedback-only LQR
f = newFig(700, 420);  hold on; grid on;
plot(Y{3,2}.t, Y{3,2}.y, 'LineWidth',1.6, sty{2}{:});
plot(Yff{1}.t, Yff{1}.y, 'LineWidth',1.4, sty{2}{:}, 'LineStyle','--');
plot(Yff{2}.t, Yff{2}.y, 'LineWidth',1.4, sty{2}{:}, 'LineStyle',':');
plot(Y{3,3}.t, Y{3,3}.y, sty{3}{:}, 'LineWidth',1.4);
yline(Q_target,'k:');
xlim([1.4 2]); xlabel('Time [s]'); ylabel('Flow [m^3/h]');
title('Load step: feedforward seeing \tau(1+\epsilon) vs LQR');
legend({'FF, \epsilon = 0','FF, \epsilon = -0.2','FF, \epsilon = +0.2','LQR (Bryson)'}, 'Location','SouthEast');
saveFig(f, 'ff_error.png');

% feedforward share: settling time and overshoot
f = newFig(900, 360);
subplot(1,2,1); plot(a, ts*1e3, 'o-', 'LineWidth',1.5, sty{2}{:}); grid on;
xline(alpha_ff,'k:','used'); xlabel('\alpha'); ylabel('Settling time [ms]'); title('Small step: settling to 5%');
subplot(1,2,2); plot(a, os, 'o-', 'LineWidth',1.5, sty{2}{:}); grid on;
xline(alpha_ff,'k:','used'); yline(5,'k--','5% band');
xlabel('\alpha'); ylabel('Overshoot [%]'); title('Small step: overshoot');
saveFig(f, 'ff_sweep.png');


%% ---------------------------------------------------------------------
function c = mkCtrl(mode, label, varargin)
    % b      how much of the command the P term sees (1 = plain PI, 0 = none)
    % alpha  share of the commanded-flow voltage fed forward
    % ffs    gain on the measured load torque, 0 = not measured
    % lpf    low-pass on the flow measurement [rad/s], Inf = none
    c = struct('mode',mode, 'label',label, 'Kp',0, 'Ki',0, 'b',1, 'alpha',0, ...
               'ffs',0, 'lpf',Inf, 'K',[], 'L',[], 'G',0);
    for k = 1:2:numel(varargin), c.(varargin{k}) = varargin{k+1}; end
end


function s = mkScen(name, T, Ts, Q_cmd)
    s.name  = name;  s.t = 0:Ts:T;  s.N = numel(s.t);
    s.Q_cmd = Q_cmd*ones(1, s.N);  s.tau_d = zeros(1, s.N);
    s.x0 = [0; 0];  s.seed = 0;
end


function [x0, u0] = equilibrium(Q, M)
    % steady state of the nonlinear plant at flow Q (scalar or row vector);
    % friction as in plantDeriv, so a fan at rest needs 0 V
    w0 = Q/M.K_out;
    i0 = (M.k_a*w0.^2 + M.tau_c*tanh(w0/0.5))/M.Kt;
    u0 = M.R*i0 + M.Ke*w0;
    x0 = [i0; w0];
end


function [di, dw] = plantDeriv(i, w, u, tau_d, R, L, Kt, Ke, J, k_a, tau_c)
    % the truth: w^2 aero load and Coulomb friction (smoothed at |w| < 0.5)
    di = (u - R*i - Ke*w)/L;
    dw = (Kt*i - k_a*w*abs(w) - tau_c*tanh(w/0.5) - tau_d)/J;
end


function o = simulate(P, M, c, s)
    R = P.R; L = P.L; Kt = P.Kt; Ke = P.Ke; J = P.J; k_a = P.k_a; tau_c = P.tau_c;
    K_out = M.K_out;  x_op = M.x_op;  Ts = M.Ts;  dt = Ts/M.nsub;  N = s.N;
    i = s.x0(1);  w = s.x0(2);

    rng(s.seed);                        % same noise sequence for every controller
    ny = M.sig_y*randn(1, N);
    ni = M.sig_i*randn(1, N);
    yf = K_out*w;  af = 1 - exp(-c.lpf*Ts);
    [~, u_ff] = equilibrium(s.Q_cmd, M);    % voltage that holds the command

    % every controller starts in steady state at the initial flow, so a step
    % tests the design and not the switch-on
    [~, u0] = equilibrium(K_out*w, M);  dxh = s.x0 - x_op;
    switch c.mode
        case 'PI',          xi = ((1 - c.alpha)*u0 + (1 - c.b)*c.Kp*K_out*w)/c.Ki;
        case {'LQR','OBS'}, xi = -(u0 + c.K(1:2)*dxh)/c.K(3);
        otherwise,          xi = 0;
    end

    y = zeros(1,N); u = zeros(1,N); iA = zeros(1,N); xh = zeros(2,N);
    for k = 1:N
        y(k) = K_out*w;  iA(k) = i;  xh(:,k) = dxh + x_op;

        yf = yf + af*(y(k) + ny(k) - yf);   % flow measurement, noisy
        dxm = [i + ni(k); yf/K_out] - x_op; % what the two sensors report
        e  = s.Q_cmd(k) - yf;

        switch c.mode
            case 'PI'                   % one sensor
                uc = c.Kp*(c.b*s.Q_cmd(k) - yf) + c.Ki*xi ...
                     + c.alpha*u_ff(k) + c.ffs*M.R/M.Kt*s.tau_d(k);
            case 'LQR'                  % two sensors: current and speed
                uc = -c.K*[dxm; xi];
            case 'OBS'                  % one sensor: control from the ESTIMATE
                uc = -c.K*[dxh; xi];
            case 'PP'                   % two sensors, no integral state
                uc = M.V_ss - c.K*dxm + c.G*(s.Q_cmd(k) - M.Q_op);
        end

        % the drive: 0 V to the rail, and no more than I_lim through R
        us = max(0, min(uc, min(P.Vmax, R*P.I_lim + Ke*w)));  u(k) = us;

        % conditional integration - without this the integrator charges
        % through the startup clamp and dumps it as overshoot on release
        if ~(us ~= uc && e*(uc - us) > 0)
            xi = xi + Ts*e;
        end

        % observer: driven by the DELIVERED input and the measurement only;
        % no disturbance term - it does not know the load
        if strcmp(c.mode, 'OBS')
            dxh = M.Ad*dxh + M.Bd*(us - M.V_ss) + c.L*((yf - M.Q_op) - K_out*dxh(2));
        end

        % plant: RK4 over the control period with the input held
        td = s.tau_d(k);
        for m = 1:M.nsub
            [a1, b1] = plantDeriv(i,             w,             us, td, R, L, Kt, Ke, J, k_a, tau_c);
            [a2, b2] = plantDeriv(i + 0.5*dt*a1, w + 0.5*dt*b1, us, td, R, L, Kt, Ke, J, k_a, tau_c);
            [a3, b3] = plantDeriv(i + 0.5*dt*a2, w + 0.5*dt*b2, us, td, R, L, Kt, Ke, J, k_a, tau_c);
            [a4, b4] = plantDeriv(i + dt*a3,     w + dt*b3,     us, td, R, L, Kt, Ke, J, k_a, tau_c);
            i = i + dt/6*(a1 + 2*a2 + 2*a3 + a4);
            w = w + dt/6*(b1 + 2*b2 + 2*b3 + b4);
        end
    end

    o.t = s.t;  o.y = y*3600;  o.u = u;  o.i = iA;  o.xhat = xh;
    o.Q_cmd = s.Q_cmd*3600;     % m^3/s -> m^3/h for display
end


function tr = riseTime(y, t, y0, y1)
    i10 = find(y >= y0 + 0.10*(y1 - y0), 1);
    i90 = find(y >= y0 + 0.90*(y1 - y0), 1);
    if isempty(i10) || isempty(i90), tr = NaN; else, tr = t(i90) - t(i10); end
end


function ts = settleTime(y, t, target, band)
    % last time outside the band; Inf if the trace ends outside it
    k = find(abs(y - target) > band, 1, 'last');
    if isempty(k), ts = 0; elseif k == numel(y), ts = Inf; else, ts = t(k); end
end


function [tr, os, ts, un] = stepMetrics(o, t0, y0, y1)
    % rise 10-90%, overshoot and 5% settling, all relative to the step
    % y0 -> y1 at t0; un is the voltage jitter once settled
    k  = o.t >= t0;  y = o.y(k);  t = o.t(k) - t0;
    tr = riseTime(y, t, y0, y1);
    os = max(0, max(y) - y1)/(y1 - y0)*100;
    ts = settleTime(y, t, y1, 0.05*(y1 - y0));
    un = std(o.u(o.t > t0 + 0.5));
end


function [d, rec, up] = dipMetrics(y, t, target, win, tol)
    % largest drop and largest rise [%] while the load is on, and the time
    % to get back within tol of the target (Inf if it never does)
    pre = y(find(t < win(1), 1, 'last'));
    idx = t >= win(1) & t <= win(2);
    d   = (pre - min(y(idx)))/pre*100;
    up  = (max(y(idx)) - pre)/pre*100;
    rec = settleTime(y(idx), t(idx) - win(1), target, tol*target);
end


function s = poleStr(p)
    s = '';
    for z = p.'
        if abs(imag(z)) < 1e-9*max(1, abs(real(z)))
            s = [s sprintf('%.6g, ', real(z))]; %#ok<AGROW>
        else
            s = [s sprintf('%.6g%+.6gj, ', real(z), imag(z))]; %#ok<AGROW>
        end
    end
    s = s(1:end-2);
end


function f = newFig(w, h)
    f = figure('Color','w', 'Position',[50 50 w h]);
    if isprop(f,'Theme'), f.Theme = 'light'; end     % R2025b batch defaults to dark
end


function saveFig(f, name)
    set(findall(f,'Type','axes'), 'Toolbar',[]);
    exportgraphics(f, fullfile('figs',name), 'Resolution',150, 'BackgroundColor','white');
end
