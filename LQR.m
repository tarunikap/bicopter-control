%% Step 3: Bi-Copter with LQR Control 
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

% Hovering bias
u_bias = [m*g/2; m*g/2];

gust_on = 3; gust_off = 5; gust_mag = 0.8;

% State: [z; theta; zdot; thetadot]
x = [0; 0.25; 0; 0];   % initial tilt

% Reference
z_ref = 0.6; theta_ref = 0.0;

% LQR Design
Q = diag([40 150 8 8]);  % penalize altitude & pitch strongly
R = eye(2)*0.2;
K = lqr(A,B,Q,R);

% History
z_hist = zeros(N,1); th_hist = z_hist;

for k=1:N
    % Error state (relative to reference)
    e = [x(1)-z_ref; x(2)-theta_ref; x(3); x(4)];
    
    % LQR control law
    u_fb = -K*e;
    u = u_bias + u_fb;

    gust = (t(k)>=gust_on && t(k)<=gust_off);
    du = [gust_mag; -gust_mag]*gust;
    u = u + du;

    % Update dynamics
    dx = A*x + B*u;
    x = x + dx*dt;

    z_hist(k)  = x(1);
    th_hist(k) = x(2);
end

figure('Color','w');
for k = 1:10:N
    clf;
    th = th_hist(k); z = z_hist(k);

    % Motor points in body frame
    P = [-l 0 0; l 0 0]';  
    R_pitch = [cos(th) 0 sin(th);
               0       1    0;
              -sin(th) 0 cos(th)];
    P_world = R_pitch*P + [0;0;z];

    % Draw body
    plot3(P_world(1,:),P_world(2,:),P_world(3,:),'k-','LineWidth',3); hold on;
    plot3(P_world(1,1),P_world(2,1),P_world(3,1),'ro','MarkerFaceColor','r');
    plot3(P_world(1,2),P_world(2,2),P_world(3,2),'bo','MarkerFaceColor','b');

    % Formatting
    axis equal; grid on;
    axis([-0.5 0.5 -0.5 0.5 0 1.2]);
    xlabel('X'); ylabel('Y'); zlabel('Z');
    title(sprintf('LQR Controlled Bi-Copter | t=%.1f s',t(k)));
    view(45,25);
    drawnow;
end
