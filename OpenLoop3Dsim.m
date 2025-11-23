%% Open-Loop Bi-Copter 3D Simulation
clear; clc; close all;

% Parameters
m = 1.0; I = 0.02; l = 0.25; g = 9.81;
dt = 0.01; T = 8; t = 0:dt:T; N = numel(t);

% Dynamics matrices
A = [0 0 1 0;
     0 0 0 1;
     0 -g 0 0;
     0 0 0 0];
B = [0 0;
     0 0;
     1/m 1/m;
     l/I -l/I];

% Initial state: [z; theta; zdot; thetadot]
x = [0; 0.25; 0; 0];   % slightly pitched forward

% Hover thrust bias
u_bias = [m*g/2; m*g/2];

% Gust disturbance
gust_on = 3; gust_off = 5; gust_mag = 0.8;

% History for plotting
z_hist = zeros(N,1); th_hist = z_hist;

for k=1:N
    gust = (t(k)>=gust_on && t(k)<=gust_off);
    du = [gust_mag; -gust_mag]*gust;
    u = u_bias + du;
    dx = A*x + B*u;
    x = x + dx*dt;
    z_hist(k)  = x(1);
    th_hist(k) = x(2);
end

%% 3D Animation
figure('Color','w');
for k = 1:10:N
    clf;
    th = th_hist(k); z = z_hist(k);

    % Motor points in body frame
    P = [-l 0 0; l 0 0]';  % 2 motors along X-axis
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
    title(sprintf('Open Loop Bi-Copter | t=%.1f s',t(k)));
    view(45,25);
    drawnow;
end
