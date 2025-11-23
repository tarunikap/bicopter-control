%% Step 1: Open-Loop Bi-Copter with Disturbance
clear; clc; close all;

% Parameters
m = 1.0; I = 0.02; l = 0.25; g = 9.81;

% State: [z; theta; z_dot; theta_dot]
A = [0 0 1 0;
     0 0 0 1;
     0 -g 0 0;
     0 0 0 0];
B = [0 0;
     0 0;
     1/m 1/m;
     l/I -l/I];

dt = 0.01; T = 8; t = 0:dt:T;
N = numel(t);

% Initial state (slightly tilted)
x = [0; 0.2; 0; 0];   % z=0, theta=0.2 rad

% Hover bias thrust (just balances gravity, no feedback)
u_bias = [m*g/2 ; m*g/2];

% Disturbance (wind gust from 3s to 5s)
gust_on = 3; gust_off = 5; gust_mag = 0.8;

z_hist = zeros(N,1); th_hist = z_hist;

for k=1:N
    % Add gust differential thrust
    gust = (t(k)>=gust_on && t(k)<=gust_off);
    du = [gust_mag ; -gust_mag] * gust;
    u = u_bias + du;

    % Dynamics
    dx = A*x + B*u;
    x = x + dx*dt;

    z_hist(k) = x(1);
    th_hist(k)= x(2);
end

%% Plots
figure;
subplot(2,1,1);
plot(t,z_hist,'k','LineWidth',1.5); hold on;
xline([gust_on gust_off],'--r','Gust');
ylabel('Altitude z (m)'); grid on;
title('Open-Loop Bi-Copter with Wind Disturbance');

subplot(2,1,2);
plot(t,rad2deg(th_hist),'b','LineWidth',1.5);
xline([gust_on gust_off],'--r','Gust');
ylabel('Pitch θ (deg)'); xlabel('Time (s)'); grid on;

%% Simple Animation
figure;
for k = 1:10:N
    clf;
    th = th_hist(k); z = z_hist(k);
    p1 = [-l; z - l*sin(th)];
    p2 = [ l; z + l*sin(th)];
    plot([p1(1) p2(1)],[p1(2) p2(2)],'k-','LineWidth',3); hold on;
    plot(p1(1),p1(2),'ro','MarkerFaceColor','r');
    plot(p2(1),p2(2),'bo','MarkerFaceColor','b');
    axis equal; axis([-0.6 0.6 -0.2 1]);
    title(sprintf('Open Loop | t=%.1f s',t(k)));
    xlabel('X'); ylabel('Z');
    grid on;
    drawnow;
end
