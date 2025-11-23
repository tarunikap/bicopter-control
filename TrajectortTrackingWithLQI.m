%% Bi-Copter: LQI tracking (circle/oval) with gust — smooth & matched
clear; clc; close all;

m = 1.10; I = 0.025; l = 0.25; g = 9.81;
dt = 0.01; T = 22; t = 0:dt:T; N = numel(t);

z_hold = 0.80;                 % cruise altitude
traj_shape = 'oval';           % 'circle' or 'oval'
r_x = 0.70; r_z = 0.35;        % set r_z=r_x for circle
omega = 0.45;
start_path_at = 6.0;

Cx = 0.25;        % x-velocity damping
Cth = 0.35;       % pitch-rate damping

gust_on = 12.0; gust_off = 15.0; gust_mag = 0.9;

u_bias = [m*g/2; m*g/2];

A = zeros(6);
A(1,4) = 1;                 % xdot
A(2,5) = 1;                 % zdot
A(3,6) = 1;                 % thetadot
A(4,3) = g;                 % xdd ≈ g*theta
A(4,4) = -Cx;               % small drag in x
A(6,6) = -Cth;              % pitch-rate damping

B = zeros(6,2);
B(5,:) = 1/m;               % zdd from total thrust
B(6,:) = [ l/I, -l/I ];     % theta_dd from diff thrust

% we "track" x and z; output selection C_r
C_r = [1 0 0 0 0 0;        % y1 = x
       0 1 0 0 0 0];       % y2 = z
D_r = zeros(2,2);

Aaug = [ A          zeros(6,2);
        -C_r        zeros(2,2) ];        % e_dot = r - y  ->  [-C  0]*[x;ei] + r

Baug = [ B;
         zeros(2,2) ];

% tune state / integrator weights
Qx = diag([ 30  40  180  10  12  12]);   % x,z,theta,xd,zd,thd
Qi = diag([ 50  50 ]);                   % integral on x, z
Q  = blkdiag(Qx, Qi);
R  = eye(2)*0.5;

Kaug = lqr(Aaug, Baug, Q, R);
Kx = Kaug(:,1:6);    Ki = Kaug(:,7:8);

x = [0; 0.05; 0; 0; 0; 0];    % near ground start
ei = [0;0];                   % integral states (for x & z)

X  = zeros(N,1);  Z = X;  TH = X;
Xr = X;           Zr = X;

for k = 1:N
    tk = t(k);

    if tk < start_path_at
        s = tk/start_path_at; s = max(0,min(1,s));
        x_ref = 0;
        z_ref = z_hold * (3*s^2 - 2*s^3); % smooth step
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
    r = [x_ref; z_ref];
    Xr(k) = x_ref; Zr(k) = z_ref;

    % update integrators: ei_dot = r - y
    y = C_r*x;
    ei = ei + (r - y)*dt;

    u_fb = -(Kx*x + Ki*ei);
    u = u_bias + u_fb;

    if (tk>=gust_on && tk<=gust_off)
        u = u + [gust_mag; -gust_mag];
    end

    xdd  = g*sin(x(3)) - Cx*x(4);
    zdd  = (u(1)+u(2))/m - g;
    thdd = (l/I)*(u(1)-u(2)) - Cth*x(6);

    dx = [ x(4);
           x(5);
           x(6);
           xdd;
           zdd;
           thdd ];

    x = x + dx*dt;

    % logs
    X(k)=x(1); Z(k)=x(2); TH(k)=x(3);
end

rotors = [-l,  l;  0, 0;  0, 0];
box = [ -0.08  0.08  0.08 -0.08;
        -0.05 -0.05  0.05  0.05;
         0      0     0     0   ];

figure('Color','w');
for k = 1:round(1/(8*dt)):N
    clf;
    Xc = X(k); Zc = Z(k); th = TH(k);

    RY = [cos(th) 0 sin(th); 0 1 0; -sin(th) 0 cos(th)];
    rotW = RY*rotors + [Xc;0;Zc];
    boxW = RY*box    + [Xc;0;Zc];

    plot3(Xr, zeros(size(Xr)), Zr, 'g--', 'LineWidth', 1.2); hold on;
    plot3(X(1:k), zeros(1,k), Z(1:k), 'k:', 'LineWidth', 1.4);

    plot3(rotW(1,:),rotW(2,:),rotW(3,:),'k-','LineWidth',3);
    fill3(boxW(1,:),boxW(2,:),boxW(3,:),[0.7 0.7 0.7]);

    % rotors
    [cx,cy,cz]=cylinder(0.055,30); cz=cz*0.01;
    surf(cx+rotW(1,1),cy+rotW(2,1),cz+rotW(3,1),'FaceColor','r','EdgeColor','none');
    surf(cx+rotW(1,2),cy+rotW(2,2),cz+rotW(3,2),'FaceColor','b','EdgeColor','none');

    axis equal; grid on;
    axis([-r_x-0.5 r_x+0.5 -0.3 0.3 0 z_hold+r_z+0.7]);
    xlabel('X'); ylabel('Y'); zlabel('Z');
    title(sprintf('LQI Tracking (%s)  |  t = %.1f s', traj_shape, t(k)));
    view(40,20);

    if t(k)>=gust_on && t(k)<=gust_off
        text(0, 0.25, z_hold+r_z+0.55, '\leftarrow Disturbance ON', ...
            'Color',[0.85 0 0], 'FontWeight','bold');
    end
    drawnow;
end

figure('Color','w');
subplot(2,1,1); hold on; grid on;
plot(t,Xr,'g--','LineWidth',1.1); plot(t,X,'k','LineWidth',1.1);
ylabel('X (m)'); legend('ref','actual'); title('X tracking');
xline([start_path_at gust_on gust_off],'--');

subplot(2,1,2); hold on; grid on;
plot(t,Zr,'g--','LineWidth',1.1); plot(t,Z,'k','LineWidth',1.1);
ylabel('Z (m)'); xlabel('Time (s)'); legend('ref','actual'); title('Z tracking');
xline([start_path_at gust_on gust_off],'--');
