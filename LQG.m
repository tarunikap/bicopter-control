%% Step 4: Bi-Copter with LQG (Trajectory Line)
clear; clc; close all;


m = 1.0; I = 0.02; l = 0.25; g = 9.81;
dt = 0.01; T = 8; t = 0:dt:T; N = numel(t);

A = [0 0 1 0;
     0 0 0 1;
     0 -g 0 0;
     0 0 0 0];
B = [0 0;
     0 0;
     1/m 1/m;
     l/I -l/I];
C_meas = [1 0 0 0;    % measure z
           0 1 0 0];  % measure theta

% Hover thrust bias
u_bias = [m*g/2; m*g/2];

gust_on = 3; gust_off = 5; gust_mag = 0.8;

% Initial true state
x_true = [0; 0.25; 0; 0];
x_hat  = [0;0;0;0];
P = eye(4)*0.05;

z_ref = 0.6; theta_ref = 0;

% LQR Design
Q = diag([40 150 8 8]); 
R = eye(2)*0.2;
K = lqr(A,B,Q,R);

% Kalman setup
Ad = eye(4) + A*dt;
Bd = B*dt;
Cd = C_meas;
Qn = diag([1e-4 1e-4 5e-3 5e-3]);
Rn = diag([0.002^2, deg2rad(0.5)^2]);

z_hist = zeros(N,1); th_hist = z_hist;

for k=1:N
    % Measurement (noisy)
    y = Cd*x_true + [0.002*randn; deg2rad(0.5)*randn];

    % Control on estimate
    ehat = [x_hat(1)-z_ref; x_hat(2)-theta_ref; x_hat(3); x_hat(4)];
    u_fb = -K*ehat;
    u = u_bias + u_fb;

    % Gust
    gust = (t(k)>=gust_on && t(k)<=gust_off);
    du = [gust_mag; -gust_mag]*gust;
    u = u + du;

    % True dynamics
    dx = A*x_true + B*u;
    x_true = x_true + dx*dt;

    % Kalman filter
    x_hat = Ad*x_hat + Bd*u;
    P = Ad*P*Ad' + Qn;
    S = Cd*P*Cd' + Rn;
    Kf = P*Cd'/S;
    x_hat = x_hat + Kf*(y - Cd*x_hat);
    P = (eye(4)-Kf*Cd)*P;

    % Log
    z_hist(k)=x_true(1); th_hist(k)=x_true(2);
end

rotors = [-l l; 0 0; 0 0];   % rotor centers
body_box = [-0.08 0.08 0.08 -0.08;
            -0.05 -0.05 0.05 0.05;
             0    0    0    0]; % fuselage

figure('Color','w');
for k=1:10:N
    clf;
    z = z_hist(k); th = th_hist(k);

    % Pitch rotation
    R_pitch = [cos(th) 0 sin(th);
               0       1    0;
              -sin(th) 0 cos(th)];
    rotW = R_pitch*rotors + [0;0;z];
    boxW = R_pitch*body_box + [0;0;z];

    % --- Dotted trajectory line (center of fuselage) ---
    plot3(zeros(1,k),zeros(1,k),z_hist(1:k),'k:','LineWidth',1.2); hold on;

    % Draw arm
    plot3(rotW(1,:),rotW(2,:),rotW(3,:),'k-','LineWidth',3);

    % Draw fuselage
    fill3(boxW(1,:),boxW(2,:),boxW(3,:),[0.6 0.6 0.6]);

    % Draw rotors (disks)
    [cx,cy,cz] = cylinder(0.06,30); cz = cz*0.01;
    surf(cx+rotW(1,1),cy+rotW(2,1),cz+rotW(3,1), ...
        'FaceColor','r','EdgeColor','none');
    surf(cx+rotW(1,2),cy+rotW(2,2),cz+rotW(3,2), ...
        'FaceColor','b','EdgeColor','none');

    % Formatting
    axis equal; grid on;
    axis([-0.6 0.6 -0.3 0.3 0 1.2]);
    xlabel('X'); ylabel('Y'); zlabel('Z');
    title(sprintf('LQG Controlled Bi-Copter | t = %.1f s',t(k)));
    view(40,20);
    drawnow;
end
