clear; clc; close all;

%% -------------------------------------------------
% SIMPLE ANIMATION OF:
% pump curve + changing system curve + moving duty point
%% -------------------------------------------------

%% 1) CONSTANTS
g   = 9.81;        % m/s^2
rho = 1000;        % kg/m^3
mu  = 1.0e-3;      % Pa.s

%% 2) PIPE / SYSTEM DATA
D = 0.040;         % pipe diameter, m
L = 118;           % pipe length, m
eps_abs = 0.046e-3; % roughness, m

K_total = 5.24;    % total minor loss coefficient

A_pipe = pi*D^2/4;

%% 3) TANK DATA
A_S = 19.6350;     % source tank cross-sectional area, m^2
A_R = 9.6211;      % receiving tank cross-sectional area, m^2

hS0 = 2.000;       % initial liquid depth in Tank S, m
hR0 = 1.000;       % initial liquid depth in Tank R, m

zS_base = 12.0;    % datum level of Tank S bottom, m
zR_base = 24.0;    % datum level of Tank R bottom, m

%% 4) PUMP CURVE
% Example quadratic pump curve:
% H_pump = a - bQ - cQ^2
% Q must be in m^3/s here
a = 23.0;
b = 4000;
c = 1.0e6;

pumpHead = @(Q) a - b*Q - c*Q.^2;

%% 5) FRICTION FACTOR FUNCTION (Haaland)
friction_factor = @(Re, rel_rough) ...
    (-1.8*log10((rel_rough/3.7)^1.11 + 6.9./Re)).^(-2);

%% 6) FLOW RANGE FOR PLOTTING
Q_plot = linspace(0, 0.0015, 300);   % m^3/s
Q_plot_Lmin = Q_plot * 1000 * 60;    % L/min

Hp_plot = pumpHead(Q_plot);

%% 7) TIME SETTINGS
dt = 5;              % s
t_max = 140000;      % s
n_steps = floor(t_max/dt);

%% 8) PREALLOCATE STORAGE
time_vec = zeros(n_steps,1);
Q_vec    = zeros(n_steps,1);
Hs_vec   = zeros(n_steps,1);

hS = hS0;
hR = hR0;

%% 9) VIDEO SETUP (optional)
makeVideo = true;

if makeVideo
    v = VideoWriter('system_curve_animation.mp4', 'MPEG-4');
    v.FrameRate = 10;
    open(v);
end

%% 10) FIGURE
figure('Color','w');
set(gcf,'Position',[100 100 1000 700]);

%% 11) TIME LOOP
for k = 1:n_steps

    t = (k-1)*dt;

    % Current free surface elevations
    zS_surface = zS_base + hS;
    zR_surface = zR_base + hR;

    % Static head difference
    delta_z = zR_surface - zS_surface;

    % Build current system curve
    Hsys_plot = zeros(size(Q_plot));

    for i = 1:length(Q_plot)
        Q = Q_plot(i);

        if Q == 0
            V = 0;
            Re = 1;
            f = 0;
        else
            V = Q / A_pipe;
            Re = rho*V*D/mu;
            rel_rough = eps_abs / D;
            f = friction_factor(Re, rel_rough);
        end

        Hsys_plot(i) = delta_z + ...
            (f*L/D + K_total) * (V^2/(2*g));
    end

    % Find operating point by minimising difference between curves
    diff_curve = abs(Hp_plot - Hsys_plot);
    [minDiff, idx] = min(diff_curve);

    Q_op = Q_plot(idx);
    H_op = Hp_plot(idx);

    % Stop if no meaningful intersection
    if minDiff > 0.5
        fprintf('No operating point found at t = %.1f s\n', t);
        time_vec = time_vec(1:k-1);
        Q_vec    = Q_vec(1:k-1);
        Hs_vec   = Hs_vec(1:k-1);
        break
    end

    % Store results
    time_vec(k) = t;
    Q_vec(k)    = Q_op;
    Hs_vec(k)   = H_op;

    % Update tank levels
    dV = Q_op * dt;

    hS = hS - dV/A_S;
    hR = hR + dV/A_R;

    % Stop condition: receiving tank rises by 8 m
    if (hR - hR0) >= 8
        time_vec = time_vec(1:k);
        Q_vec    = Q_vec(1:k);
        Hs_vec   = Hs_vec(1:k);
    end

    %% -------- PLOT ANIMATION FRAME --------
    clf

    % Top plot: pump and system curves
    subplot(2,1,1)
    plot(Q_plot_Lmin, Hp_plot, 'b-', 'LineWidth', 2); hold on
    plot(Q_plot_Lmin, Hsys_plot, 'r-', 'LineWidth', 2);
    plot(Q_op*1000*60, H_op, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 8);

    xlabel('Flow rate, Q (L/min)')
    ylabel('Head (m)')
    title(sprintf('Pump curve, system curve and operating point at t = %.0f s', t))
    legend('Pump curve','System curve','Operating point','Location','best')
    grid on
    xlim([0 max(Q_plot_Lmin)])
    ylim([0 max([Hp_plot Hsys_plot])+2])

    % Bottom plot: flow rate versus time
    subplot(2,1,2)
    plot(time_vec(1:k)/60, Q_vec(1:k)*1000*60, 'k-', 'LineWidth', 2)
    xlabel('Time (min)')
    ylabel('Flow rate (L/min)')
    title('Flow rate changing with time')
    grid on
    xlim([0 t_max/60])

    drawnow

    if makeVideo
        frame = getframe(gcf);
        writeVideo(v, frame);
    end

    % break if target reached
    if (hR - hR0) >= 8
        fprintf('Target reached at t = %.1f s\n', t);
        break
    end
end

%% 12) CLOSE VIDEO
if makeVideo
    close(v);
    fprintf('Video saved as system_curve_animation.mp4\n');
end