%% Bi-Copter: Oval Tracking with Gust + Payload Drop
clear; clc; close all;

%% -------- Parameters --------
m_drone = 1.10;          % drone mass [kg]
m_payload = 0.40;        % payload mass [kg]
m = m_drone + m_payload; % initial total mass
I = 0.025; l = 0.25; g = 9.81;

dt = 0.01; T = 26; t = 0:dt:T; N = numel(t);

z_hold = 0.8; traj_shape = 'oval';
r_x = 0.7; r_z = 0.35; omega = 0.45;
start_path_at = 6.0;

% Disturbance
gust_on = 12.0; gust_off = 15.0; gust_mag = 0.9;

% Payload drop at ~3/4 of oval trajectory
drop_time = 18.0;   % sec

Cx=0.25; Cth=0.35;

%% -------- System dynamics (linearized) --------
A = zeros(6); A(1,4)=1; A(2,5)=1; A(3,6)=1;
A(4,3)=g; A(4,4)=-Cx; A(6,6)=-Cth;

B = zeros(6,2);
B(5,:) = 1/m; B(6,:) = [l/I -l/I];

Cmeas = [1 0 0 0 0 0; 0 1 0 0 0 0];

%% -------- LQI design --------
Aaug=[A,zeros(6,2); -Cmeas,zeros(2,2)];
Baug=[B; zeros(2,2)];
Qx=diag([30 40 180 10 12 12]); Qi=diag([60 60]);
Q=blkdiag(Qx,Qi); R=eye(2)*0.5;
Kaug=lqr(Aaug,Baug,Q,R);
Kx=Kaug(:,1:6); Ki=Kaug(:,7:8);

u_bias=[m*g/2; m*g/2];

%% -------- Simulation --------
x=[0;0.05;0;0;0;0];
ei=[0;0];
X=zeros(N,1); Z=X; TH=X; Xr=X; Zr=X; mass=zeros(N,1);

smoothstep=@(s) max(0,min(1, s.^2 .* (3-2*s)));

for k=1:N
    tk=t(k);

    % Reference
    if tk<start_path_at
        s=smoothstep(tk/start_path_at);
        x_ref=0; z_ref=z_hold*s;
    else
        tau=tk-start_path_at;
        x_ref=r_x*cos(omega*tau);
        z_ref=z_hold+r_z*sin(omega*tau);
    end
    r=[x_ref; z_ref]; Xr(k)=x_ref; Zr(k)=z_ref;

    % Payload drop
    if abs(tk-drop_time)<dt/2
        m=m_drone;        % drop payload
        fprintf('Payload dropped at t=%.2f s\n',tk);
    end
    B(5,:)=1/m; u_bias=[m*g/2; m*g/2];

    % Control law (integral action)
    ei=ei+(r - Cmeas*x)*dt;
    u_fb=-(Kx*x+Ki*ei); u=u_bias+u_fb;

    % Gust
    if (tk>=gust_on && tk<=gust_off)
        u=u+[gust_mag; -gust_mag];
    end

    % Dynamics
    xdd=g*sin(x(3))-Cx*x(4);
    zdd=(u(1)+u(2))/m-g;
    thdd=(l/I)*(u(1)-u(2))-Cth*x(6);
    dx=[x(4);x(5);x(6);xdd;zdd;thdd];
    x=x+dx*dt;

    % Logs
    X(k)=x(1); Z(k)=x(2); TH(k)=x(3); mass(k)=m;
end

%% -------- Results --------
figure('Color','w');
subplot(3,1,1); hold on; grid on;
plot(t,Xr,'g--'); plot(t,X,'k');
ylabel('X (m)'); legend('ref','actual');
xline([start_path_at gust_on gust_off drop_time],'--');
title('X Tracking');

subplot(3,1,2); hold on; grid on;
plot(t,Zr,'g--'); plot(t,Z,'k');
ylabel('Z (m)'); legend('ref','actual');
xline([start_path_at gust_on gust_off drop_time],'--');
title('Z Tracking');

subplot(3,1,3); hold on; grid on;
plot(t,mass,'k','LineWidth',1.5);
ylabel('Mass (kg)'); xlabel('Time (s)');
xline(drop_time,'r--','LineWidth',1.2);
title('Payload Drop');
