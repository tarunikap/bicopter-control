%% Bi-Copter: Climb then Track Circle/Oval in XZ direction (PID + Gust)  
clear; clc; close all;

m = 1.10;        % mass [kg]
I = 0.025;       % pitch inertia [kg*m^2]
l = 0.25;        % half arm length [m]
g = 9.81;        % gravity [m/s^2]
dt = 0.005; T = 22; t = 0:dt:T; N = numel(t);

z_hold   = 0.80;     % target altitude for Phase 1 & path center
traj_shape = 'oval'; % 'circle' or 'oval'
r_x = 0.70;          % ellipse radius along X
r_z = 0.35;          % ellipse radius along Z (set r_z=r_x for a circle)
omega = 0.45;        % path angular speed [rad/s]
start_path_at = 6.0; % time to switch from climb to path [s]

gust_on = 12.0; gust_off = 15.0; gust_mag = 0.9;  % [N] +/- on the two rotors

Cx = 0.20;          % horizontal (x) damping [1/s]
Ctheta = 0.25;      % pitch-rate damping [1/s]

Kp_z = 45;   Ki_z = 12;   Kd_z = 12;
% Position -> desired pitch (outer) using PD on x
Kp_x = 2.4;  Kd_x = 1.2;
% Inner pitch loop -> differential thrust
Kp_th = 22;  Kd_th = 5.5;

% Limits
theta_cmd_lim = deg2rad(18);   % limit desired pitch (±18 deg)
u_min = 0;                      % no negative thrust

% x = [ x ; z ; theta ; xdot ; zdot ; thetadot ]
x = [ 0 ; 0.05 ; 0 ; 0 ; 0 ; 0 ];   % start near ground, small noise

% Hover bias (keeps altitude at steady state when z = z_hold)
u_bias = [m*g/2 ; m*g/2];  % [uL ; uR] (N)

% Logs
X = zeros(N,1); Z = zeros(N,1); TH = zeros(N,1);
Xref = zeros(N,1); Zref = zeros(N,1);

int_z = 0;   % altitude integral term

smoothstep = @(s) max(0,min(1, s.^2 .* (3 - 2*s)));

for k = 1:N
    tk = t(k);

    % Phase 1: climb to z_hold, keep x_ref = 0
    if tk < start_path_at
        s = smoothstep(tk / start_path_at);
        x_ref = 0.0;
        z_ref = z_hold * s;

    % Phase 2: track circle/oval centered at (0, z_hold)
    else
        tau = tk - start_path_at;
        if strcmpi(traj_shape,'circle')
            rx = r_x; rz = r_x; % circle
        else
            rx = r_x; rz = r_z; % oval/ellipse
        end
        x_ref = rx * cos(omega * tau);
        z_ref = z_hold + rz * sin(omega * tau);
    end

    % Altitude PID (on z)
    ez = z_ref - x(2);
    int_z = int_z + ez*dt;
    u_z = Kp_z*ez + Ki_z*int_z - Kd_z*x(5);

    % Outer position loop (x) -> desired pitch
    ex = x_ref - x(1);
    evx = -x(4);
    theta_des = Kp_x*ex + Kd_x*evx;
    theta_des = max(-theta_cmd_lim, min(theta_cmd_lim, theta_des));

    % Inner pitch loop for differential thrust
    e_th = theta_des - x(3);
    u_th = Kp_th*e_th - Kd_th*x(6);     % "torque-like" command

    % Mix to rotor thrusts
    u_total = m*g + u_z;                % total thrust about hover
    u_diff  = (2*l) * u_th;             % map to thrust difference
    uL = max(u_min, (u_total + u_diff)/2);
    uR = max(u_min, (u_total - u_diff)/2);

    % Add wind gust as differential thrust
    if (tk >= gust_on) && (tk <= gust_off)
        uL = uL +  gust_mag;
        uR = uR -  gust_mag;
    end
    u = [uL; uR];

    % xdd ≈ g*sin(theta) - Cx*xdot  (horizontal accel from tilt)
    xdd  = g*sin(x(3)) - Cx*x(4);

    % zdd = (uL+uR)/m - g
    zdd  = (uL + uR)/m - g;

    % thetadd = (l/I)*(uL - uR) - Ctheta*thetadot
    thetadd = (l/I)*(uL - uR) - Ctheta*x(6);

    % Integrate (RK4 for better stability)
    f = @(xx) [ xx(4);
                xx(5);
                xx(6);
                g*sin(xx(3)) - Cx*xx(4);
                (u(1)+u(2))/m - g;
                (l/I)*(u(1)-u(2)) - Ctheta*xx(6) ];

    k1 = f(x);
    k2 = f(x + 0.5*dt*k1);
    k3 = f(x + 0.5*dt*k2);
    k4 = f(x + dt*k3);
    x  = x + dt*(k1 + 2*k2 + 2*k3 + k4)/6;

    % Logs
    X(k) = x(1);  Z(k) = x(2);  TH(k) = x(3);
    Xref(k) = x_ref; Zref(k) = z_ref;
end

rotorR = 0.06;    % rotor disc radius (for drawing only)
box_w  = 0.10;    % fuselage width (y)
box_l  = 0.16;    % fuselage length (x)

% Geometry in body frame (Y is narrow, we fly in X-Z plane)
box = [ -box_l/2,  box_l/2,  box_l/2, -box_l/2;
        -box_w/2, -box_w/2,  box_w/2,  box_w/2;
         0,         0,        0,        0      ];

rotors = [ -l,  l;   0, 0;   0, 0 ];

figure('Color','w');
for k = 1: round(1/(6*dt)) : N
    clf;

    % Current pose
    Xc = X(k); Zc = Z(k); th = TH(k);

    % Rotation about Y (pitch)
    RY = [ cos(th)  0  sin(th);
           0        1  0;
          -sin(th)  0  cos(th) ];

    boxW   = RY*box   + [Xc; 0; Zc];
    rotsW  = RY*rotors + [Xc; 0; Zc];

    plot3(Xref, zeros(size(Xref)), Zref, 'g--', 'LineWidth', 1.2); hold on;
    plot3(X(1:k), zeros(1,k), Z(1:k), 'k:', 'LineWidth', 1.4);

    plot3(rotsW(1,:), rotsW(2,:), rotsW(3,:), 'k-', 'LineWidth', 3);

    fill3(boxW(1,:), boxW(2,:), boxW(3,:), [0.7 0.7 0.7], 'EdgeColor','k');

    [cx,cy,cz] = cylinder(rotorR, 30); cz = cz*0.01;
    surf(cx+rotsW(1,1), cy+rotsW(2,1), cz+rotsW(3,1), 'FaceColor','r','EdgeColor','none');
    surf(cx+rotsW(1,2), cy+rotsW(2,2), cz+rotsW(3,2), 'FaceColor','b','EdgeColor','none');

    axis equal; grid on;
    pad = max([r_x r_z 0.6]);
    axis([ -r_x-0.4, r_x+0.4, -0.35, 0.35, 0, z_hold + r_z + 0.6 ]);
    xlabel('X'); ylabel('Y'); zlabel('Z');
    title(sprintf('%s tracking (PID)  |  t = %.1f s', upper(traj_shape), t(k)));
    view(40, 18);

    if t(k)>=gust_on && t(k)<=gust_off
        text(0, 0.25, z_hold + r_z + 0.4, '\leftarrow Disturbance ON', 'Color',[0.85 0 0], 'FontWeight','bold');
    end
    drawnow;
end

figure('Color','w');
subplot(2,1,1); hold on; grid on;
plot(t, Xref, 'g--', 'LineWidth',1.2); plot(t, X, 'k', 'LineWidth',1.2);
ylabel('X (m)'); legend('ref','actual'); title('Path Tracking (X)');
xline([start_path_at gust_on gust_off],'--');

subplot(2,1,2); hold on; grid on;
plot(t, Zref, 'g--', 'LineWidth',1.2); plot(t, Z, 'k', 'LineWidth',1.2);
ylabel('Z (m)'); xlabel('Time (s)'); legend('ref','actual'); title('Altitude Tracking (Z)');
xline([start_path_at gust_on gust_off],'--');
