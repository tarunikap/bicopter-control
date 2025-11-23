%% Bi-Copter: Circle/Oval Path Tracking with LQR + Disturbance
clear; clc; close all;

%% ---------- Parameters ----------
m = 1.1; I = 0.025; l = 0.25; g = 9.81;
dt = 0.01; T = 22; t = 0:dt:T; N = numel(t);

% Reference trajectory parameters
z_hold = 0.8;
traj_shape = 'oval';  % 'circle' or 'oval'
r_x = 0.7; r_z = 0.35; omega = 0.45;
start_path_at = 6.0;

% Disturbance
gust_on = 12; gust_off = 15; gust_mag = 0.9;

%% ---------- System Dynamics ----------
% State: [x; z; theta; xdot; zdot; thetadot]
A = [0 0 0 1 0 0;
     0 0 0 0 1 0;
     0 0 0 0 0 1;
     0 0 -g 0 0 0;
     0 -g 0 0 0 0;
     0 0 0 0 0 0];
B = [0 0;
     0 0;
     0 0;
     0 0;
     1/m 1/m;
     l/I -l/I];

% Hover bias thrust
u_bias = [m*g/2; m*g/2];

%% ---------- LQR Design ----------
Q = diag([50 50 150 10 10 10]); % state weights
R = eye(2)*0.5;                % input weights
K = lqr(A,B,Q,R);

%% ---------- Simulation ----------
x = [0;0;0;0;0;0]; % initial state
X = zeros(N,1); Z = X; TH = X; 
Xref = X; Zref = X;

for k=1:N
    tk = t(k);

    % Reference
    if tk < start_path_at
        s = min(1, tk/start_path_at);
        x_ref = 0; z_ref = s*z_hold;
    else
        tau = tk - start_path_at;
        if strcmpi(traj_shape,'circle')
            x_ref = r_x*cos(omega*tau);
            z_ref = z_hold + r_x*sin(omega*tau);
        else
            x_ref = r_x*cos(omega*tau);
            z_ref = z_hold + r_z*sin(omega*tau);
        end
    end

    % State error relative to reference
    e = [x(1)-x_ref; x(2)-z_ref; x(3); x(4); x(5); x(6)];

    % LQR control
    u_fb = -K*e;
    u = u_bias + u_fb;

    % Gust disturbance
    if (tk>=gust_on && tk<=gust_off)
        u = u + [gust_mag; -gust_mag];
    end

    % Dynamics (Euler integration)
    dx = A*x + B*u;
    x = x + dx*dt;

    % Log
    X(k)=x(1); Z(k)=x(2); TH(k)=x(3);
    Xref(k)=x_ref; Zref(k)=z_ref;
end

%% ---------- Visualization ----------
rotors = [-l l; 0 0; 0 0];
box = [-0.08 0.08 0.08 -0.08;
       -0.05 -0.05 0.05 0.05;
        0    0    0    0];

figure('Color','w');
for k=1:round(1/(8*dt)):N
    clf;
    Xc = X(k); Zc = Z(k); th = TH(k);

    R_pitch = [cos(th) 0 sin(th);
               0 1 0;
              -sin(th) 0 cos(th)];
    rotW = R_pitch*rotors + [Xc;0;Zc];
    boxW = R_pitch*box + [Xc;0;Zc];

    % Reference vs actual
    plot3(Xref,zeros(size(Xref)),Zref,'g--','LineWidth',1.2); hold on;
    plot3(X(1:k),zeros(1,k),Z(1:k),'k:','LineWidth',1.4);

    % Arm
    plot3(rotW(1,:),rotW(2,:),rotW(3,:),'k-','LineWidth',3);

    % Fuselage
    fill3(boxW(1,:),boxW(2,:),boxW(3,:),[0.7 0.7 0.7]);

    % Rotors
    [cx,cy,cz]=cylinder(0.05,30); cz=cz*0.01;
    surf(cx+rotW(1,1),cy+rotW(2,1),cz+rotW(3,1),'FaceColor','r','EdgeColor','none');
    surf(cx+rotW(1,2),cy+rotW(2,2),cz+rotW(3,2),'FaceColor','b','EdgeColor','none');

    axis equal; grid on;
    axis([-r_x-0.5 r_x+0.5 -0.3 0.3 0 z_hold+r_z+0.6]);
    xlabel('X'); ylabel('Y'); zlabel('Z');
    title(sprintf('LQR Path Tracking (%s) | t=%.1f s',traj_shape,t(k)));
    view(40,20);
    drawnow;
end

%% ---------- Tracking Plots ----------
figure('Color','w');
subplot(2,1,1); hold on; grid on;
plot(t,Xref,'g--','LineWidth',1.2); plot(t,X,'k','LineWidth',1.2);
ylabel('X (m)'); legend('ref','actual'); title('X Tracking');
xline([start_path_at gust_on gust_off],'--');

subplot(2,1,2); hold on; grid on;
plot(t,Zref,'g--','LineWidth',1.2); plot(t,Z,'k','LineWidth',1.2);
ylabel('Z (m)'); xlabel('Time (s)'); legend('ref','actual'); title('Z Tracking');
xline([start_path_at gust_on gust_off],'--');
