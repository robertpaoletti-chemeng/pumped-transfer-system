clear; clc; close all;

%% Pumped transfer between two open tanks
% Transient pumped transfer from open Tank S to open Tank R
% Variable Darcy friction factor using Haaland equation
% Event stops:
% (i) Tank R rises by 8 m
% (ii) no operating point exists
% (iii) flow drops below Qmin

%% -----------------------------
% 1) INPUT DATA
% ------------------------------

% Fluid properties
rho = 1000;              % kg/m^3
mu  = 1.0e-3;            % Pa.s
g   = 9.81;              % m/s^2

% Pipe data
D = 0.040;               % m
L = 118.0;               % m
eps_abs = 0.046e-3;      % m (commercial steel roughness)
eps_rel = eps_abs / D;

% Minor losses
K_entrance   = 0.50;     % sharp-edged entrance
K_gate_suct  = 0.13;     % fully open gate valve
K_check      = 2.00;     % hinged check valve fully open
K_gate_disch = 0.13;     % fully open gate valve
K_elbow      = 0.74;     % standard 90 deg elbow
nElbows      = 2;
K_exit       = 1.00;     % discharge into large tank

K_total = K_entrance + K_gate_suct + K_check + K_gate_disch ...
        + nElbows*K_elbow + K_exit;

% Tank geometry
DS = 5.0;                % m
HS = 8.0;                % m
hS0 = 5.5;               % m

DR = 3.5;                % m
HR = 10.0;               % m
hR0 = 1.2;               % m

AS = pi*DS^2/4;          % m^2
AR = pi*DR^2/4;          % m^2

% Initial free-surface elevation difference
DeltaZ0 = 10.0;          % m

% Stopping criteria
targetRiseR = 8.0;       % m
Qmin_Lmin   = 10.0;      % L/min

% Pump curve: H_p(Q) = a0 + a1*Q + a2*Q^2, Q in L/min, H in m
a0 = 23.0;
a1 = -0.098214;
a2 = -1.786e-4;

% Time stepping
dt = 5.0;
tMax = 2.0e6;            % s safety limit

%% -----------------------------
% 2) PRE-CALCULATIONS
% ------------------------------

Ap = pi*D^2/4;                 % m^2
velFactor = 1/(60000*Ap);      % v = velFactor * Q(L/min)

fprintf('--- LOCKED INPUT CHECK ---\n');
fprintf('A_S              = %.4f m^2\n', AS);
fprintf('A_R              = %.4f m^2\n', AR);
fprintf('K_total          = %.4f\n', K_total);
fprintf('Initial Delta z  = %.3f m\n', DeltaZ0);
fprintf('Q_min            = %.3f L/min\n\n', Qmin_Lmin);

%% -----------------------------
% 3) INITIAL OPERATING POINT CHECK
% ------------------------------

[Q0_Lmin, fD0, hasOp0, iter0] = solveOperatingPointVariableFD( ...
    DeltaZ0, a0, a1, a2, rho, mu, D, L, eps_rel, K_total, g, Ap);

if ~hasOp0
    error('No valid positive operating point exists at t = 0.');
end

fprintf('Initial positive Q    = %.4f L/min\n', Q0_Lmin);
fprintf('Initial Haaland f_D   = %.5f\n', fD0);
fprintf('Initial iterations    = %d\n\n', iter0);

%% -----------------------------
% 4) STORAGE ARRAYS
% ------------------------------

maxSteps = floor(tMax/dt) + 1;

t      = zeros(maxSteps,1);
hS     = zeros(maxSteps,1);
hR     = zeros(maxSteps,1);
DeltaZ = zeros(maxSteps,1);

Q      = zeros(maxSteps,1);      % L/min
Hp     = zeros(maxSteps,1);      % m
Hsys   = zeros(maxSteps,1);      % m
vel    = zeros(maxSteps,1);      % m/s
Re     = zeros(maxSteps,1);      % -
fD     = zeros(maxSteps,1);      % variable Darcy friction factor
resid  = zeros(maxSteps,1);      % Hp - Hsys
nIter  = zeros(maxSteps,1);      % iterations per step

% Initial conditions
i = 1;
t(i)      = 0;
hS(i)     = hS0;
hR(i)     = hR0;
DeltaZ(i) = DeltaZ0;

%% -----------------------------
% 5) TRANSIENT SIMULATION
% ------------------------------

stopEvent = '';
stopTime  = NaN;

while true

    % Solve operating point with variable f_D
    [Q_i, fD_i, hasOp, iterCount] = solveOperatingPointVariableFD( ...
        DeltaZ(i), a0, a1, a2, rho, mu, D, L, eps_rel, K_total, g, Ap);

    if ~hasOp
        stopEvent = 'Event (ii): no operating point exists';
        stopTime  = t(i);
        break;
    end

    % Store current hydraulic state
    Q(i)     = Q_i;
    fD(i)    = fD_i;
    nIter(i) = iterCount;

    vel(i)   = velFactor * Q(i);
    Re(i)    = rho * vel(i) * D / mu;
    Hp(i)    = a0 + a1*Q(i) + a2*Q(i)^2;

    Csys_i   = ((fD(i)*L/D) + K_total) * (velFactor^2) / (2*g);
    Hsys(i)  = DeltaZ(i) + Csys_i*Q(i)^2;
    resid(i) = Hp(i) - Hsys(i);

    % Checks
    if Q(i) <= 0
        stopEvent = 'Event (ii): computed operating point is non-physical (Q <= 0)';
        stopTime  = t(i);
        break;
    end

    if Q(i) < Qmin_Lmin
        stopEvent = 'Event (iii): flow dropped below Q_min';
        stopTime  = t(i);
        break;
    end

    riseR = hR(i) - hR0;
    if riseR >= targetRiseR
        stopEvent = 'Event (i): Tank R rose by target amount';
        stopTime  = t(i);
        break;
    end

    if hS(i) <= 0
        stopEvent = 'Safety stop: Tank S emptied before formal stopping criterion';
        stopTime  = t(i);
        break;
    end

    if hR(i) >= HR
        stopEvent = 'Safety stop: Tank R overflowed before formal stopping criterion';
        stopTime  = t(i);
        break;
    end

    if t(i) >= tMax
        stopEvent = 'Safety stop: maximum simulation time reached';
        stopTime  = t(i);
        break;
    end

    % Euler step
    Q_m3s = Q(i) / 60000;

    dhSdt = -Q_m3s / AS;
    dhRdt =  Q_m3s / AR;

    iNext = i + 1;

    t(iNext)      = t(i) + dt;
    hS(iNext)     = hS(i) + dhSdt*dt;
    hR(iNext)     = hR(i) + dhRdt*dt;
    DeltaZ(iNext) = DeltaZ(i) + (dhRdt - dhSdt)*dt;

    % Consistency check on DeltaZ
    DeltaZ_geom = DeltaZ0 + (hR(iNext)-hR0) + (hS0-hS(iNext));
    if abs(DeltaZ(iNext) - DeltaZ_geom) > 1e-8
        error('Delta z update inconsistency detected at step %d.', iNext);
    end

    i = iNext;
end

% Trim arrays
t      = t(1:i);
hS     = hS(1:i);
hR     = hR(1:i);
DeltaZ = DeltaZ(1:i);
Q      = Q(1:i);
Hp     = Hp(1:i);
Hsys   = Hsys(1:i);
vel    = vel(1:i);
Re     = Re(1:i);
fD     = fD(1:i);
resid  = resid(1:i);
nIter  = nIter(1:i);

%% -----------------------------
% 6) POST-PROCESSING CHECKS
% ------------------------------

riseR_final = hR(end) - hR0;

Vtrans_from_S = AS * (hS0 - hS(end));
Vtrans_to_R   = AR * (hR(end) - hR0);
volError      = Vtrans_from_S - Vtrans_to_R;

maxResidual = max(abs(resid));

Re_min = min(Re(Re>0));
Re_max = max(Re);

fD_min = min(fD(fD>0));
fD_max = max(fD);

%% -----------------------------
% 7) REPORT TO COMMAND WINDOW
% ------------------------------

fprintf('\n--- SIMULATION COMPLETE ---\n');
fprintf('%s\n', stopEvent);
fprintf('Stop time                 = %.2f s (%.2f min, %.2f h)\n', ...
    stopTime, stopTime/60, stopTime/3600);

fprintf('\n--- FINAL STATE ---\n');
fprintf('Final Tank S depth        = %.4f m\n', hS(end));
fprintf('Final Tank R depth        = %.4f m\n', hR(end));
fprintf('Tank R rise               = %.4f m\n', riseR_final);
fprintf('Final Delta z             = %.4f m\n', DeltaZ(end));
fprintf('Final flowrate            = %.4f L/min\n', Q(end));
fprintf('Final velocity            = %.4f m/s\n', vel(end));
fprintf('Final Reynolds number     = %.2f\n', Re(end));
fprintf('Final Haaland f_D         = %.5f\n', fD(end));

fprintf('\n--- MASS BALANCE CHECK ---\n');
fprintf('Volume lost by Tank S     = %.6f m^3\n', Vtrans_from_S);
fprintf('Volume gained by Tank R   = %.6f m^3\n', Vtrans_to_R);
fprintf('Volume balance error      = %.6e m^3\n', volError);

fprintf('\n--- OPERATING POINT CHECK ---\n');
fprintf('Max |Hp - Hsys| residual  = %.6e m\n', maxResidual);

fprintf('\n--- FLOW REGIME CHECK ---\n');
fprintf('Minimum Reynolds number   = %.2f\n', Re_min);
fprintf('Maximum Reynolds number   = %.2f\n', Re_max);
if Re_min > 4000
    fprintf('Flow remains turbulent throughout the simulation: PASS\n');
else
    fprintf('Flow does NOT remain fully turbulent throughout: CHECK REQUIRED\n');
end

fprintf('\n--- VARIABLE FRICTION FACTOR CHECK ---\n');
fprintf('Minimum Haaland f_D       = %.5f\n', fD_min);
fprintf('Maximum Haaland f_D       = %.5f\n', fD_max);
fprintf('Max iterations in a step  = %d\n', max(nIter));

fprintf('\n--- STOPPING CRITERIA CHECK ---\n');
fprintf('Target Tank R rise        = %.3f m\n', targetRiseR);
fprintf('Q_min                     = %.3f L/min\n', Qmin_Lmin);
if riseR_final >= targetRiseR
    fprintf('Event (i) achieved: PASS\n');
end
if Q(end) < Qmin_Lmin
    fprintf('Event (iii) achieved: PASS\n');
end

%% -----------------------------
% 8) PLOTS
% ------------------------------

figure;
plot(t/60, Q, 'LineWidth', 1.6);
xlabel('Time (min)');
ylabel('Flowrate Q (L/min)');
title('Flowrate vs Time');
grid on;

figure;
plot(t/60, hS, 'LineWidth', 1.6); hold on;
plot(t/60, hR, 'LineWidth', 1.6);
xlabel('Time (min)');
ylabel('Water depth (m)');
title('Tank Depths vs Time');
legend('Tank S','Tank R','Location','best');
grid on;

figure;
plot(t/60, DeltaZ, 'LineWidth', 1.6);
xlabel('Time (min)');
ylabel('\Delta z (m)');
title('Free-Surface Elevation Difference vs Time');
grid on;

figure;
plot(t/60, Re, 'LineWidth', 1.6); hold on;
yline(4000, '--', 'Turbulent threshold');
xlabel('Time (min)');
ylabel('Reynolds number');
title('Reynolds Number vs Time');
grid on;

figure;
plot(t/60, fD, 'LineWidth', 1.6);
xlabel('Time (min)');
ylabel('Darcy friction factor');
title('Haaland Darcy Friction Factor vs Time');
grid on;

Qplot = linspace(0, max(Q)*1.10, 400);

Hp_plot = a0 + a1*Qplot + a2*Qplot.^2;

% Initial system curve
Csys_init = ((fD(1)*L/D) + K_total) * (velFactor^2) / (2*g);
Hsys_init = DeltaZ(1) + Csys_init * Qplot.^2;

% Final system curve
Csys_final = ((fD(end)*L/D) + K_total) * (velFactor^2) / (2*g);
Hsys_final = DeltaZ(end) + Csys_final * Qplot.^2;

figure;
plot(Qplot, Hp_plot, 'LineWidth', 1.8); hold on;
plot(Qplot, Hsys_init, 'LineWidth', 1.8);
plot(Qplot, Hsys_final, 'LineWidth', 1.8);

% Mark initial and final operating points
plot(Q(1), Hp(1), 'o', 'MarkerSize', 8, 'LineWidth', 1.5);
plot(Q(end), Hp(end), 's', 'MarkerSize', 8, 'LineWidth', 1.5);

xlabel('Q (L/min)');
ylabel('Head (m)');
title('Pump Curve with Initial and Final System Curves');
legend('Pump curve', 'Initial system curve', 'Final system curve', ...
       'Initial operating point', 'Final operating point', ...
       'Location', 'best');
grid on;
xlim([0, max(Qplot)]);
ylim([0, max([Hp_plot, Hsys_final])*1.05]);

%% -----------------------------
% 9) HELPER FUNCTIONS
% ------------------------------

function [Qsol, fDsol, hasOp, iterCount] = solveOperatingPointVariableFD( ...
    DeltaZ, a0, a1, a2, rho, mu, D, L, eps_rel, K_total, g, Ap)

    % Iterative operating-point solve because f_D depends on Re, which depends on Q.
    % Start from a reasonable initial guess
    Qguess = 50.0;      % L/min
    tolQ   = 1e-8;
    maxIter = 100;

    hasOp = false;
    Qsol = NaN;
    fDsol = NaN;
    iterCount = 0;

    for k = 1:maxIter
        iterCount = k;

        % Compute current friction factor from current Q guess
        v_guess = (Qguess/60000) / Ap;
        Re_guess = rho * v_guess * D / mu;

        if Re_guess <= 0
            return;
        end

        fD_guess = haalandDarcy(Re_guess, eps_rel);

        % Build system coefficient using this f_D
        Csys = ((fD_guess*L/D) + K_total) * (1/(60000*Ap))^2 / (2*g);

        % Solve pump = system:
        % a0 + a1*Q + a2*Q^2 = DeltaZ + Csys*Q^2
        % (a2 - Csys)Q^2 + a1*Q + (a0 - DeltaZ) = 0
        A = a2 - Csys;
        B = a1;
        C = a0 - DeltaZ;

        disc = B^2 - 4*A*C;
        if disc < 0
            return;
        end

        r1 = (-B + sqrt(disc)) / (2*A);
        r2 = (-B - sqrt(disc)) / (2*A);

        positiveRoots = [r1 r2];
        positiveRoots = positiveRoots(positiveRoots > 0 & isreal(positiveRoots));

        if isempty(positiveRoots)
            return;
        end

        % Choose smaller positive root as physical operating point
        Qnew = min(positiveRoots);

        if abs(Qnew - Qguess) < tolQ
            Qsol = Qnew;
            fDsol = fD_guess;
            hasOp = true;
            return;
        end

        Qguess = Qnew;
    end

    % If max iterations reached, still return latest value if physical
    Qsol = Qguess;
    v_guess = (Qsol/60000) / Ap;
    Re_guess = rho * v_guess * D / mu;
    fDsol = haalandDarcy(Re_guess, eps_rel);
    hasOp = true;
end

function f = haalandDarcy(Re, epsRel)
    if Re <= 0
        f = NaN;
        return;
    end
    f = 1 / (-1.8*log10((epsRel/3.7)^1.11 + 6.9/Re))^2;
end