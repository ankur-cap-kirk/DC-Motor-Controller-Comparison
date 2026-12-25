% Duct fan control: PI, feedforward PI, LQR, LQR with observer and pole placement
% on the same simulated fan.
%
% Plant: nonlinear motor and fan (torque k_a*w^2, Coulomb friction) and the air in
% the duct. Controllers: discrete at 10 kHz, 0-24 V, noisy sensors. The main study
% controls the fan speed, shown as the flow it gives in a clean duct [m^3/h]. The
% filter study controls the airflow itself (see DETAILS.md).
%
% A. Guruprasad, June 2026. Revised December 2026.

clear; clc; close all;
diary off;  if isfile('results.txt'), delete('results.txt'); end
diary('results.txt');

%% Motor and fan
% FAULHABER 2342 S 024 CR, series datasheet edition 2026-03-23
R     = 7.14;      L  = 264e-6;         % [ohm], [H]
Kt    = 28.6e-3;   Ke = 60/(2*pi*334);  % [N.m/A], 334 rpm/V -> [V.s/rad]
tau_c = 0.99e-3;                        % friction torque, Coulomb [N.m]
Vmax  = 24;        I_rated = 0.846;     % [V], [A]
% 80 mm axial impeller on the motor shaft: estimates, not data
J     = 5.8e-7 + 0.5*0.020*0.040^2;     % rotor + impeller as a 20 g, 40 mm solid disc
w_op  = 4000*2*pi/60;                   % 4000 rpm moves 85 m^3/h
Q_op  = 85/3600;
K_out = Q_op/w_op;                      % fan law, flow ~ speed [m^3/s per rad/s]
k_a   = 8.0e-3/w_op^2;                  % fan law, torque = k_a*w^2, 8 mNm at 4000 rpm
% fan pressure f_a*w^2 - f_b*Q^2 through the two datasheet points of a real 80 mm
% fan (NMB 08038RA-12N-EL, 4500 rpm): 115 Pa at zero flow, 105 m^3/h in free air
f_a   = 115/(4500*2*pi/60)^2;
f_b   = 115/(105/3600)^2;
K_d   = f_a*w_op^2/Q_op^2 - f_b;        % clean duct and filter take K_d*Q^2
m_air = 1.2*1/(pi*0.040^2);             % air inertia, density*length/area, 1 m of duct
I_ss  = (k_a*w_op^2 + tau_c)/Kt;
V_ss  = R*I_ss + Ke*w_op;
fprintf('operating point: %.1f mNm, %.3f A, %.2f V, %.0f Pa\n', Kt*I_ss*1e3, I_ss, V_ss, K_d*Q_op^2);
assert(abs(Kt - Ke)/Kt < 0.01, 'Kt and Ke are the same constant in SI: check the units');
assert(I_ss < I_rated && V_ss < Vmax, 'the operating point exceeds the ratings');

%% Linear model about the operating point: x = [i; w], u = voltage, y = flow
B_lin = 2*k_a*w_op;                     % slope of k_a*w^2, not the ratio torque/speed
A     = [-R/L, -Ke/L; Kt/J, -B_lin/J];
B     = [1/L; 0];
C     = [0, K_out];
Ts    = 1e-4;                           % designed in discrete time, because the current
sysd  = c2d(ss(A, B, C, 0), Ts);        % reacts faster (37 us) than one sample
Ad    = sysd.A;  Bd = sysd.B;
fprintf('open-loop poles: %s\n', mat2str(eig(A), 6));

%% LQR with an integral state, xi = sum of Ts*(command - flow)
Aa = [Ad, zeros(2,1); -Ts*C, 1];
Ba = [Bd; 0];
% Bryson weights, 1/max^2: 3 A, 40 rad/s, 1 m^3/h for 0.1 s, and the voltage
% that the 24 V rail leaves above the operating point
K_lqr = dlqr(Aa, Ba, diag(1./[3, 40, 2.8e-5].^2), 1/(Vmax - V_ss)^2);
p_lqr = log(eig(Aa - Ba*K_lqr))/Ts;     % s-plane equivalents
fprintf('LQR: K = %s, poles %s\n', mat2str(K_lqr, 4), mat2str(p_lqr, 6));

% the same law as a PI. the current follows i = (u - Ke*w)/R with a 37 us time
% constant, so feeding it back only rescales the loop. the P term sees the flow
% but not the command
as_pi   = @(K) [(K(2) - K(1)*Ke/R)/K_out, -K(3)]/(1 + K(1)/R);
pi_lqr  = as_pi(K_lqr);
K_naive = dlqr(Aa, Ba, eye(3), 1);      % equal weights: ignores the integral state
fprintf('LQR as a PI: Kp = %.0f, Ki = %.0f\n', pi_lqr);
fprintf('LQR with Q = I as a PI: Kp = %.0f, Ki = %.2f, slowest pole %.1e rad/s\n', as_pi(K_naive), ...
        max(log(eig(Aa - Ba*K_naive))/Ts));

%% Observer: current and speed from the flow signal alone
w_obs = 2000;                           % observer speed [rad/s], see the sweep below
p_el  = min(eig(A));                    % the electrical pole stays where it is
L_obs = place(Ad', C', exp([-w_obs, p_el]*Ts))';

%% Pole placement with a static prefilter, no integral state
K_pp = place(Ad, Bd, exp([min(real(p_lqr)), max(real(p_lqr))]*Ts));
G_pp = 1/(C/(eye(2) - Ad + Bd*K_pp)*Bd);

%% PI: with the current taken as instant, the plant is kdc/(tau_m*s + 1)
B_eff = B_lin + Kt*Ke/R;
tau_m = J/B_eff;
kdc   = K_out*Kt/(R*B_eff);
zeta  = 1.5;  wn = 20.9;                % overdamped on purpose
Kp    = (2*zeta*wn*tau_m - 1)/kdc;
Ki    = wn^2*tau_m/kdc;
fprintf('PI: Kp = %.0f V/(m^3/s), Ki = %.0f V/m^3\n', Kp, Ki);

%% PI and LQR on the airflow, which follows the speed with a lag tau_air
tau_air = m_air*Q_op/(2*f_a*w_op^2);
Kp_air  = tau_m/(2*kdc*tau_air);        % magnitude optimum: the zero cancels tau_m, the
Ki_air  = Kp_air/tau_m;                 % rest is second order with a damping of 0.7
sys3    = c2d(ss([A, [0; 0]; 0, K_out/tau_air, -1/tau_air], [B; 0], [0 0 1], 0), Ts);
Ab = [sys3.A, zeros(3,1); 0 0 -Ts 1];
Bb = [sys3.B; 0];
K_air   = dlqr(Ab, Bb, diag(1./[3, 40, 40*K_out, 2.8e-5].^2), 1/(Vmax - V_ss)^2);    % weights as above
fast    = 8.6;                          % with gains this much higher the PI is as noisy as this LQR
fprintf('air lag %.0f ms; PI on airflow: Kp = %.0f, Ki = %.0f; LQR: K = %s\n', tau_air*1e3, Kp_air, Ki_air, mat2str(K_air, 3));

%% Loop margins, broken at the plant input
Aobs  = [Ad - L_obs*C - Bd*K_lqr(1:2), -Bd*K_lqr(3); 0 0 1];    % flow in, -u out
piz   = @(Kp, Ki) tf([Kp, Ki*Ts - Kp], [1, -1], Ts);
loops = {'PI',                     piz(Kp, Ki)*sysd; ...
         'LQR',                    ss(Aa, Ba, K_lqr, 0, Ts); ...
         'LQR + observer',         ss(Aobs, [L_obs; -Ts], K_lqr, 0, Ts)*sysd; ...
         'PI on airflow',          piz(Kp_air, Ki_air)*sys3; ...
         'PI on airflow, fast',    piz(fast*Kp_air, fast*Ki_air)*sys3; ...
         'LQR on airflow + speed', ss(Ab, Bb, K_air, 0, Ts); ...
         '  without the speed',    ss(Ab, Bb, K_air.*[1 0 1 1], 0, Ts)};
pm = zeros(1, 7);
for k = 1:7
    [gm, pm(k), ~, wc] = margin(loops{k,2});
    fprintf('%-22s margins: %.1f dB, %.1f deg, crossover %.1f rad/s\n', loops{k,1}, 20*log10(gm), pm(k), wc);
end

%% Model, controllers and scenarios
% M is what the controllers know. the real fan is M too, unless a study changes it
M = struct('R',R, 'L',L, 'Kt',Kt, 'Ke',Ke, 'J',J, 'k_a',k_a, 'tau_c',tau_c, 'Vmax',Vmax, 'I_lim',Inf, ...
           'Ad',Ad, 'Bd',Bd, 'x_op',[I_ss; w_op], 'V_ss',V_ss, 'K_out',K_out, 'Ts',Ts, 'nsub',5, ...
           'f_a',f_a, 'f_b',f_b, 'K_d',K_d, 'm_air',m_air, ...
           'sig_y',0.25/3600, 'sig_i',0.010);   % sensor noise, 1 sigma: 0.25 m^3/h, 10 mA

% b: share of the command the P term sees.  alpha: share of the holding voltage fed
% forward.  ff: gain on the measured load.  lpf: low-pass on the flow signal [rad/s].
% air: 1 = controls the airflow, 0 = the speed
ctl = repmat(struct('name','Standard PI', 'Kp',Kp, 'Ki',Ki, 'b',1, 'alpha',0, 'ff',0, ...
                    'lpf',Inf, 'K',[], 'L',[], 'G',0, 'air',0), 1, 6);
ctl(2).name = 'Feedforward PI';          ctl(2).alpha = 0.6;     ctl(2).ff = 1;
ctl(3).name = 'LQR (Bryson)';            ctl(3).K = K_lqr;
ctl(4).name = 'PI at the LQR gains';     ctl(4).Kp = pi_lqr(1);  ctl(4).Ki = pi_lqr(2);  ctl(4).b = 0;
ctl(5).name = 'LQR + observer';          ctl(5).K = K_lqr;       ctl(5).L = L_obs;
ctl(6).name = 'Pole place + prefilter';  ctl(6).K = [K_pp, 0];   ctl(6).G = G_pp;

% command Q [m^3/h], load torque tau_d [N.m], duct and filter resistance clog [x clean],
% starting flow Q0 [m^3/h]
scen = @(T) struct('t',0:Ts:T, 'Q',85 + 0*(0:Ts:T), 'tau_d',0*(0:Ts:T), 'clog',1 + 0*(0:Ts:T), 'Q0',0, 'seed',0);
sc   = [scen(1), scen(1.5), scen(3), scen(4)];      % small step, startup, load step, gust
sc(1).Q(sc(1).t < 0.2) = 80;  sc(1).Q0 = 80;
sc(3).tau_d(sc(3).t > 1.5 & sc(3).t < 2.75) = 4e-3;
rng(1);  g = filter(Ts/0.05, [1, Ts/0.05 - 1], randn(size(sc(4).t)));   % 50 ms low-pass
sc(4).tau_d = 1.5e-3*sin(3*sc(4).t) + 6e-4*g/std(g);

Y = cell(4, 6);
for s = 1:4
    for c = 1:6, Y{s,c} = simulate(M, M, ctl(c), sc(s)); end
end

%% Results, all on the true flow. NaN or Inf = never
fprintf('\nSmall step 80 -> 85 m^3/h\n%-22s %8s %8s %8s %8s %8s\n', '', 'rise','OS[%]','settle','u noise','peak i');
for c = 1:6
    fprintf('%-22s %8.4f %8.2f %8.4f %8.3f %8.2f\n', ctl(c).name, stepMetrics(Y{1,c}), max(Y{1,c}.i));
end

Plim = with(M, 'I_lim', 2*I_rated);
fprintf('\nStartup (limited = settling with a %.2f A drive limit)\n%-22s %8s %8s %8s %8s %8s\n', Plim.I_lim, ...
        '', 'rise','settle','peak i','rail[s]','limited');
for c = 1:6
    o  = Y{2,c};
    S1 = stepinfo(o.y, o.t, 85, 0);
    S2 = stepinfo(simulate(Plim, M, ctl(c), sc(2)).y, o.t, 85, 0);
    fprintf('%-22s %8.3f %8.3f %8.2f %8.3f %8.3f\n', ctl(c).name, S1.RiseTime, S1.SettlingTime, ...
            max(o.i), max([0, o.t(o.u >= Vmax)]), S2.SettlingTime);
end
o = simulate(M, M, with(ctl(3), 'K', K_naive), sc(2));
naive = mean(o.y(o.t > 1));
fprintf('LQR with Q = I: %.2f m^3/h, it never starts\n', naive);

dips = zeros(20, 6);  held = zeros(1, 6);           % dips are small: 20 noise seeds
fprintf('\nLoad step, +4 mNm\n%-22s %8s %8s %8s %8s\n', '', 'dip[%]','std','back[s]','flow');
for c = 1:6
    for n = 1:20, dips(n,c) = dipMetrics(simulate(M, M, ctl(c), with(sc(3), 'seed', n))); end
    o = Y{3,c};  [~, ~, back] = dipMetrics(o);
    held(c) = mean(o.y(o.t >= 2.25 & o.t < 2.75));
    fprintf('%-22s %8.3f %8.3f %8.3f %8.2f\n', ctl(c).name, mean(dips(:,c)), std(dips(:,c)), back, held(c));
end

fprintf('\nGust, t > 1 s\n%-22s %8s %8s\n', '', 'RMS err','max err');
for c = 1:6
    e = Y{4,c}.y(Y{4,c}.t > 1) - 85;
    fprintf('%-22s %8.3f %8.3f\n', ctl(c).name, rms(e), max(abs(e)));
end

Qs = [20 40 60 85 110];  os = zeros(6, 5);  ts = os;
fprintf('\nStartup to %s m^3/h: overshoot [%%] | settling [s]\n', mat2str(Qs));
for c = 1:6
    for k = 1:5
        o = simulate(M, M, ctl(c), with(sc(2), 'Q', Qs(k) + 0*sc(2).t));
        S = stepinfo(o.y, o.t, Qs(k), 0);
        os(c,k) = S.Overshoot;  ts(c,k) = S.SettlingTime;
    end
    fprintf('%-22s %s |%s\n', ctl(c).name, sprintf(' %6.1f', os(c,:)), sprintf(' %6.3f', ts(c,:)));
end

%% Where the voltage noise comes from: silence one sensor, or low-pass a PI like the observer
runs = {'LQR, both sensors noisy',      ctl(3), M; ...
        'LQR, perfect current sensor',  ctl(3), with(M, 'sig_i', 0); ...
        'LQR, perfect flow sensor',     ctl(3), with(M, 'sig_y', 0); ...
        'LQR + observer',               ctl(5), M; ...
        'PI at the LQR gains + filter', with(ctl(4), 'lpf', w_obs), M; ...
        'Standard PI + filter',         with(ctl(1), 'lpf', w_obs), M};
u_std = zeros(1, 6);
fprintf('\nVoltage noise at 85 m^3/h\n%-30s %8s %8s\n', '', 'u noise','dip[%]');
for k = 1:6
    o = simulate(M, runs{k,3}, runs{k,2}, sc(3));
    u_std(k) = std(o.u(o.t > 1 & o.t < 1.5));
    fprintf('%-30s %8.3f %8.2f\n', runs{k,1}, u_std(k), dipMetrics(o));
end

%% Feedforward that measures the load 20% wrong
eps_ff = [-0.2 0 0.2];  Yff = cell(1, 3);  err_ff = zeros(1, 3);
fprintf('\nFeedforward load error\n%8s %8s %8s\n', 'eps','drop[%]','rise[%]');
for k = 1:3
    Yff{k} = simulate(M, M, with(ctl(2), 'ff', 1 + eps_ff(k)), sc(3));
    [d, up] = dipMetrics(Yff{k});
    err_ff(k) = max(d, up);
    fprintf('%8.2f %8.2f %8.2f\n', eps_ff(k), d, up);
end

%% PI gain grid
fprintf('\nPI gains\n%8s %8s %8s %8s %8s %8s %8s %8s\n', 'Kp','Ki','rise','OS[%]','settle','u noise','dip[%]','back[s]');
for Kp_t = [2000 4000 8000]
    for Ki_t = Kp_t*[4 8 16]
        cg = ctl(1);  cg.Kp = Kp_t;  cg.Ki = Ki_t;
        [d, ~, back] = dipMetrics(simulate(M, M, cg, sc(3)));
        fprintf('%8d %8d %8.4f %8.2f %8.4f %8.3f %8.2f %8.3f\n', Kp_t, Ki_t, stepMetrics(simulate(M, M, cg, sc(1))), d, back);
    end
end

%% Wrong plant: 100 random motors and fans, controllers unchanged, no sensor noise
% R and L +/-20%, Kt and Ke +/-10%, J, k_a and friction +/-50%, all at once. the first
% fan is exact. every run starts at 85 m^3/h and has 1 s to settle before the load
rng(7);  f = [ones(1, 6); 1 + (2*rand(100, 6) - 1).*[0.2 0.2 0.1 0.5 0.5 0.5]];
quiet = with(with(M, 'sig_y', 0), 'sig_i', 0);
hit   = scen(1.5);  hit.t = hit.t + 0.5;  hit.Q0 = 85;  hit.tau_d(hit.t > 1.5) = 4e-3;
idx   = [1 2 3 5];  mc = zeros(101, 4);  off = mc;
for n = 1:101
    P = M;  P.R = f(n,1)*R;  P.L = f(n,2)*L;  P.Kt = f(n,3)*Kt;  P.Ke = f(n,3)*Ke;
    P.J = f(n,4)*J;  P.k_a = f(n,5)*k_a;  P.tau_c = f(n,6)*tau_c;
    for k = 1:4
        o = simulate(P, quiet, ctl(idx(k)), hit);
        [d, up] = dipMetrics(o);  mc(n,k) = max(d, up);  off(n,k) = abs(o.y(end) - 85);
    end
end
fprintf('\nLoad step on 100 random motors and fans: largest flow change [%%]\n%-22s %8s %8s %8s\n', '', 'exact','median','worst');
for k = 1:4
    fprintf('%-22s %8.3f %8.3f %8.3f\n', ctl(idx(k)).name, mc(1,k), median(mc(2:end,k)), max(mc(2:end,k)));
end

%% The filter clogs: duct and filter 5 times harder to blow through, then slowly up to 14 times
fc = ctl([1 3 1 1 3]);
[fc.name] = deal('PI on speed', 'LQR on speed', 'PI on airflow', 'PI on airflow, fast', 'LQR on airflow + speed');
[fc(3:5).air] = deal(1);
fc(3).Kp = Kp_air;       fc(3).Ki = Ki_air;
fc(4).Kp = fast*Kp_air;  fc(4).Ki = fast*Ki_air;
fc(5).K = K_air;
jump = scen(3);  jump.clog(jump.t > 1.5) = 5;
X = cell(1, 5);  air = zeros(1, 5);  back = air;
fprintf('\nFilter 5 times harder to blow through: real airflow\n%-22s %8s %8s %8s %8s %8s\n', ...
        '', 'flow','drop[%]','back[s]','rpm','u noise');
for c = 1:5
    o = simulate(M, M, fc(c), jump);  X{c} = o;
    [d, ~, back(c)] = dipMetrics(with(o, 'y', o.q));
    air(c) = mean(o.q(o.t > 2.5));
    fprintf('%-22s %8.1f %8.1f %8.3f %8.0f %8.3f\n', fc(c).name, air(c), d, back(c), ...
            mean(o.rpm(o.t > 2.5)), std(o.u(o.t > 1 & o.t < 1.5)));
end
slow  = scen(14);  slow.Q0 = 85;  slow.clog = max(1, slow.t);
Z     = {simulate(M, M, fc(1), slow), simulate(M, M, fc(3), slow)};
limit = slow.clog(find(Z{2}.q < 0.99*85, 1));
fprintf('clogging slowly: airflow control holds 85 m^3/h (within 1%%) up to %.1f times\n', limit);

%% Observer pole sweep
fprintf('\nObserver poles\n%8s %8s %8s %8s\n', '','','dip[%]','u noise');
for p = [-500 -2000 -8000 -20000 -2000; p_el p_el p_el p_el -20000]
    o = simulate(M, M, with(ctl(5), 'L', place(Ad', C', exp(p*Ts))'), sc(3));
    fprintf('%8.0f %8.0f %8.3f %8.3f\n', p, dipMetrics(o), std(o.u(o.t > 1 & o.t < 1.5)));
end

%% Feedforward share sweep
share = 0:0.1:1;  sweep = zeros(numel(share), 4);
for k = 1:numel(share)
    sweep(k,:) = stepMetrics(simulate(M, M, with(ctl(2), 'alpha', share(k)), sc(1)));
end
fprintf('\nFeedforward share\n%8s %8s %8s %8s\n', 'alpha','rise','OS[%]','settle');
fprintf('%8.2f %8.4f %8.2f %8.4f\n', [share; sweep(:,1:3)']);

%% Self-check: the claims the README rests on
d_pi  = max(cellfun(@(p, q) max(abs(p.y - q.y)), Y(:,3), Y(:,4)));
d_obs = max(abs(Y{1,3}.y - Y{1,5}.y));
o     = simulate(M, with(M, 'nsub', 20), ctl(3), sc(2));
assert(max(abs(o.y - Y{2,3}.y)) < 1e-5, 'the results depend on the integration step');
assert(d_pi < 0.05, 'the LQR and the PI at its gains no longer match');
assert(d_obs < 0.05, 'the observer version no longer steps like the LQR');
assert(all(dips(:,2) < dips(:,3) & dips(:,3) < dips(:,1)), 'dip order FF < LQR < PI broken');
assert(max(err_ff) < min(dips(:,3)), 'feedforward with a 20% load error no longer beats the LQR');
assert(u_std(2) > 0.98*u_std(1) && u_std(4) < 0.5*u_std(1) && abs(u_std(5)/u_std(4) - 1) < 0.1, 'noise claims broken');
assert(all(abs(held(1:5) - 85) < 0.02) && held(6) < 84.5, 'offset under load changed');
assert(all(os(3,:) < 3) && all(isfinite(ts(3,:))), 'the LQR no longer follows every setpoint');
assert(naive < 1, 'the LQR with Q = I starts now');
assert(all(mc(:,2) < mc(:,3) & mc(:,3) < mc(:,1)) && max(off(:)) < 0.05, 'a random fan breaks the order FF < LQR < PI or misses 85');
assert(median(mc(2:end,2)) > 10*mc(1,2), 'the random fans no longer disturb the feedforward');
assert(all(air(1:2) < 70) && all(abs(air(3:5) - 85) < 0.1), 'only airflow control should hold the airflow');
assert(pm(6) > 2*pm(5) && back(5) < 0.7*back(4), 'on the airflow the LQR no longer beats an equally noisy PI');
fprintf('\nself-check passed: PI at the LQR gains within %.3f m^3/h of the LQR, observer within %.3f\n', d_pi, d_obs);
diary off

%% Figures
if ~isfolder('figs'), mkdir('figs'); end
% the PI at the LQR gains is dotted over the LQR because the two coincide
sty  = {{'Color','#257de0'}, {'Color','#f47230'}, {'Color','#00b894','LineWidth',3}, ...
        {'Color','k','LineStyle',':'}, {'Color','#6a4ce2','LineStyle','--'}, {'Color','#777777','LineStyle','-.'}};
volt = [3 1 2 6 5];                     % voltage plots: noisiest first
name = {ctl.name};

% the two README figures, light and dark for GitHub's two themes. the labels sit on the lines
look = {'light','#ffffff','#59636e',''; 'dark','#0d1117','#9198a1','_dark'};
n = 1:100:numel(Z{1}.t);                 % a few points are enough for the shaded area
for k = 1:2
    [theme, paper, ink, tag] = look{k,:};
    blue = {'Color','#257de0', 'LineWidth',2.5};
    f = newFig(820, 340, theme);
    fill([Z{1}.t(n), flip(Z{2}.t(n))], [Z{1}.q(n), flip(Z{2}.q(n))], [0.15 0.49 0.88], 'FaceAlpha',0.13, 'EdgeColor','none');
    panel(Z, 'q', 1:2, {{'Color',ink, 'LineWidth',2.5}, blue}, [1 12], [45 91], 'Airflow [m^3/h]');
    xlabel('Resistance of filter and duct (1 = clean)');
    text([2.6 2.6 7.2 9.3], [55 87.8 73 87.8], {'controller measures the fan speed', 'controller measures the airflow', ...
         'lost air', 'motor at full voltage'}, 'Color',ink, 'FontSize',13);
    saveFig(f, ['clogging' tag '.png'], paper, ink);

    f = newFig(820, 340, theme);
    panel(Y(3,:), 'y', [1 3 4 2], {blue, {'Color','#f47230', 'LineWidth',2.5}, {'Color','#00b894', 'LineWidth',6}, ...
          {'Color',paper, 'LineStyle','none', 'Marker','.', 'MarkerSize',9, 'MarkerIndices',1:60:30001}}, ...
          [1.46 1.9], [84.25 85.13], 'Flow [m^3/h]');
    xticks(1.5:0.05:1.9);  xticklabels(string(0:50:400));  xlabel('Time after the load goes up [ms]');
    text([1.595 1.558 1.502], [84.45 84.9 85.085], {'standard PI', 'LQR, and a PI with its gains (dots)', ...
         'PI that is told the load'}, 'Color',ink, 'FontSize',13);
    saveFig(f, ['loadstep' tag '.png'], paper, ink);
end

f = newFig(1100, 640);  tiledlayout(2, 2, 'TileSpacing','compact', 'Padding','compact');
for s = 3:4
    span = [1 sc(s).t(end)];
    nexttile;  h = panel(Y(s,:), 'y', 1:6, sty, span, [84 86], 'Flow [m^3/h]');
    if s == 3, title('Load step'); else, title('Gusty inlet'); end
    nexttile;  area(sc(s).t, sc(s).tau_d*1e3, 'FaceColor',[.85 .85 .85]);  grid on;
    xlim(span);  ylim([-4 5]);  xlabel('Time [s]');  ylabel('\tau_d [mNm]');  title('Load disturbance');
end
lg = legend(h, name, 'NumColumns',6);  lg.Layout.Tile = 'south';
saveFig(f, 'comparison.png');

f = newFig(1100, 420);
subplot(1,2,1);  panel(Y(2,:), 'y', 1:6, sty, [0 0.4], [0 100], 'Flow [m^3/h]');  title('Startup');
legend(name, 'Location','SouthEast');
subplot(1,2,2);  panel(Y(3,:), 'y', 1:6, sty, [1.4 2], [84 85.3], 'Flow [m^3/h]');  title('Load step at t = 1.5 s (zoom)');
saveFig(f, 'zoom.png');

f = newFig(1100, 620);
subplot(2,1,1);  h = panel(Y(1,:), 'y', 1:6, sty, [0.18 0.4], [79.5 86], 'Flow [m^3/h]');
h(7) = plot(sc(1).t, sc(1).Q, 'k-', 'LineWidth',0.8);  legend(h, [name, {'Command'}], 'Location','SouthEast');
title('Small step 80 \rightarrow 85 m^3/h (no saturation)');
subplot(2,1,2);  panel(Y(1,:), 'u', volt, sty, [0.18 0.4], [11 20], 'u [V]');
saveFig(f, 'smallstep.png');

f = newFig(700, 420);
panel([Yff([2 1 3]), Y(3,3)], 'y', 1:4, {sty{2}, [sty{2} {'LineStyle','--'}], [sty{2} {'LineStyle',':'}], sty{3}(1:2)}, ...
      [1.4 2], [84.6 85.2], 'Flow [m^3/h]');
title('Load step: feedforward seeing \tau(1+\epsilon) vs LQR');
legend({'FF, \epsilon = 0','FF, \epsilon = -0.2','FF, \epsilon = +0.2','LQR (Bryson)'}, 'Location','SouthEast');
saveFig(f, 'ff_error.png');

f = newFig(1100, 420);
pis = {sty{1}, sty{1}, [sty{1} {'LineStyle','--'}], [sty{1} {'LineStyle',':'}], sty{3}(1:2)};
subplot(1,2,1);  h = panel(Z, 'q', 1:2, pis([1 3]), [1 14], [40 95], 'Real airflow [m^3/h]');  title('The filter clogs slowly');
xline(limit, 'k:', 'motor at 24 V', 'LabelOrientation','horizontal');  xlabel('Resistance of duct and filter, times clean');
legend(h, {fc([1 3]).name}, 'Location','SouthWest');
subplot(1,2,2);  h = panel(X, 'q', [1 3 4 5], pis, [1.4 2.2], [60 90], 'Real airflow [m^3/h]');
title('5 times harder to blow through at t = 1.5 s');  legend(h, {fc([1 3 4 5]).name}, 'Location','East');
saveFig(f, 'filter.png');

f = newFig(1100, 620);
subplot(2,1,1);  panel(Y(2,:), 'u', volt, sty, [0 0.3], [0 26], 'u [V]');  title('Startup: voltage and current');
yline(V_ss, 'k:', 'V_{ss}', 'LabelHorizontalAlignment','left');
subplot(2,1,2);  h = panel(Y(2,:), 'i', volt, sty, [0 0.3], [0 3.6], 'i [A]');
yline(I_rated, 'k:', 'rated');  yline(Vmax/R, 'k--', 'stall');  legend(h, name(volt), 'Location','East');
saveFig(f, 'effort.png');

f = newFig(900, 360);
subplot(1,2,1);  plot(share, sweep(:,3)*1e3, 'o-', 'LineWidth',1.5, sty{2}{:});  grid on;  xline(ctl(2).alpha, 'k:', 'used');
xlabel('\alpha');  ylabel('Settling time [ms]');  title('Small step: settling to 5%');
subplot(1,2,2);  plot(share, sweep(:,2), 'o-', 'LineWidth',1.5, sty{2}{:});  grid on;  xline(ctl(2).alpha, 'k:', 'used');
yline(5, 'k--', '5% band');  xlabel('\alpha');  ylabel('Overshoot [%]');  title('Small step: overshoot');
saveFig(f, 'ff_sweep.png');

function o = simulate(P, M, c, s)
    % P is the real fan, M the model the controllers know
    R = P.R; L = P.L; Kt = P.Kt; Ke = P.Ke; J = P.J; k_a = P.k_a; tau_c = P.tau_c;
    K_out = M.K_out;  Q_op = K_out*M.x_op(2);  Ts = M.Ts;  dt = Ts/M.nsub;
    Q = s.Q/3600;  N = numel(Q);  q = s.Q0/3600;
    rng(s.seed);                        % same noise sequence for every controller
    ny = M.sig_y*randn(1, N);
    ni = M.sig_i*randn(1, N);
    nq = M.sig_y*randn(1, N);           % airflow sensor, as good as the speed sensor

    % every controller starts in steady state at the initial flow. an LQR whose
    % integrator starts at zero heads for 85 m^3/h first, whatever was commanded
    [x0, u0]  = equilibrium(s.Q0/3600, M);
    [~, u_ff] = equilibrium(Q, M);      % voltage that holds the command
    i = x0(1);  w = x0(2);  dxh = x0 - M.x_op;  xi = 0;
    yf = K_out*w;  af = 1 - exp(-c.lpf*Ts);
    dx = dxh;  if c.air, dx = [dxh; q - Q_op]; end
    if isempty(c.K),       xi = ((1 - c.alpha)*u0 + (1 - c.b)*c.Kp*yf)/c.Ki;
    elseif c.K(end) ~= 0,  xi = (M.V_ss - u0 - c.K(1:end-1)*dx)/c.K(end);  end

    y = zeros(1, N);  u = y;  cur = y;  qa = y;
    for k = 1:N
        y(k) = K_out*w;  cur(k) = i;  qa(k) = q;
        if c.air, yf = q + nq(k); else, yf = yf + af*(y(k) + ny(k) - yf); end      % measured flow
        e  = Q(k) - yf;
        if isempty(c.K)                             % PI
            uc = c.Kp*(c.b*Q(k) - yf) + c.Ki*xi + c.alpha*u_ff(k) + c.ff*M.R/M.Kt*s.tau_d(k);
        else                                        % state feedback, on the estimate or the sensors
            if ~isempty(c.L)
                dx = dxh;
            elseif c.air
                dx = [i + ni(k); w + ny(k)/K_out; yf] - [M.x_op; Q_op];
            else
                dx = [i + ni(k); yf/K_out] - M.x_op;
            end
            uc = M.V_ss - c.K*[dx; xi] + c.G*(Q(k) - Q_op);
        end
        us = max(0, min([uc, P.Vmax, R*P.I_lim + Ke*w]));  u(k) = us;

        % anti-windup: no integration while the limit holds and the error pushes further
        if us == uc || e*(uc - us) <= 0, xi = xi + Ts*e; end

        % the observer sees the delivered voltage and the flow, not the load
        if ~isempty(c.L), dxh = M.Ad*dxh + M.Bd*(us - M.V_ss) + c.L*(yf - Q_op - K_out*dxh(2)); end

        td = s.tau_d(k);
        for m = 1:M.nsub                            % RK4 with the voltage held
            [a1, b1] = plantDeriv(i,             w,             us, td, R, L, Kt, Ke, J, k_a, tau_c);
            [a2, b2] = plantDeriv(i + 0.5*dt*a1, w + 0.5*dt*b1, us, td, R, L, Kt, Ke, J, k_a, tau_c);
            [a3, b3] = plantDeriv(i + 0.5*dt*a2, w + 0.5*dt*b2, us, td, R, L, Kt, Ke, J, k_a, tau_c);
            [a4, b4] = plantDeriv(i + dt*a3,     w + dt*b3,     us, td, R, L, Kt, Ke, J, k_a, tau_c);
            i = i + dt/6*(a1 + 2*a2 + 2*a3 + a4);
            w = w + dt/6*(b1 + 2*b2 + 2*b3 + b4);
        end
        q = q + Ts*(P.f_a*w^2 - (P.f_b + s.clog(k)*P.K_d)*q*abs(q))/P.m_air;       % the air is slow: one step
    end
    o = struct('t',s.t, 'y',y*3600, 'q',qa*3600, 'rpm',y/K_out*30/pi, 'u',u, 'i',cur);
end

function [di, dw] = plantDeriv(i, w, u, tau_d, R, L, Kt, Ke, J, k_a, tau_c)
    % separate arguments, not a struct: it runs over 100 million times
    di = (u - R*i - Ke*w)/L;
    dw = (Kt*i - k_a*w*abs(w) - tau_c*tanh(w/0.5) - tau_d)/J;
end

function [x0, u0] = equilibrium(Q, M)
    % steady state at flow Q; friction as in plantDeriv, so a fan at rest needs 0 V
    w0 = Q/M.K_out;
    i0 = (M.k_a*w0.^2 + M.tau_c*tanh(w0/0.5))/M.Kt;
    u0 = M.R*i0 + M.Ke*w0;
    x0 = [i0; w0];
end

function m = stepMetrics(o)
    % small step: rise 10-90% [s], overshoot [%], 5% settling [s], voltage noise once settled [V]
    k = o.t >= 0.2;
    S = stepinfo(o.y(k), o.t(k) - 0.2, 85, 80, 'SettlingTimeThreshold',0.05);
    m = [S.RiseTime, S.Overshoot, S.SettlingTime, std(o.u(o.t > 0.7))];
end

function s = with(s, field, value)
    % a copy of s with one field changed
    s.(field) = value;
end

function [d, up, back] = dipMetrics(o)
    % load step: largest drop and rise [%], time to get back within 0.5% [s]
    on = o.t >= 1.5 & o.t <= 2.75;  y = o.y(on);  t = o.t(on) - 1.5;
    y0 = o.y(find(o.t < 1.5, 1, 'last'));
    d  = (1 - min(y)/y0)*100;
    up = (max(y)/y0 - 1)*100;
    back = max([0, t(abs(y - 85) > 0.005*85)]);
    if back == t(end), back = Inf; end
end

function h = panel(Y, field, order, sty, xl, yl, ylab)
    hold on;  grid on;  h = gobjects(1, numel(order));
    for k = 1:numel(order)
        o = Y{order(k)};  h(k) = plot(o.t, o.(field), 'LineWidth',1.4, sty{order(k)}{:});
    end
    if any(strcmp(field, {'y','q'})), yline(85, 'k:'); end
    if any(strcmp(field, {'u','i'})), set(h, 'LineWidth',1); end            % thin, or the noise looks bigger
    xlim(xl);  ylim(yl);  ylabel(ylab);  xlabel('Time [s]');
end

function f = newFig(w, h, theme)
    if nargin < 3, theme = 'light'; end                 % R2025b batch defaults to dark
    f = figure('Color','w', 'Position',[50 50 w h]);
    if isprop(f, 'Theme'), f.Theme = theme; end
end

function saveFig(f, name, paper, ink)
    if nargin < 3
        paper = 'white';
    else                                                % README figures: axes and target line in the theme's grey
        set(gca, 'Color','none', 'XColor',ink, 'YColor',ink, 'FontSize',12, 'XGrid','off', 'Box','off', 'TickLength',[0 0]);
        set(findall(f, 'Type','constantline'), 'Color',ink);
    end
    set(findall(f, 'Type','axes'), 'Toolbar',[]);
    exportgraphics(f, fullfile('figs', name), 'Resolution',150, 'BackgroundColor',paper);
end
