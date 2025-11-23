%% Bi-Copter: Oval Path + Gust + Payload Drop (Live Animation with Falling Payload)
clear; clc; close all;

m_drone = 1.10; m_payload = 0.40; m = m_drone + m_payload;
I = 0.025; l = 0.25; g = 9.81;
dt = 0.01; T = 26; t = 0:dt:T; N = numel(t);

z_hold = 0.8; traj_shape = 'oval';
r_x = 0.7; r_z = 0.35; omega = 0.45;
start_path_at = 6.0;

% Disturbance (gust)
gust_on = 12.0; gust_off = 15.0; gust_mag = 0.9;

% Payload drop
drop_time = 18.0;
payload_dropped = false;
payload_pos = [];

Cx=0.25; Cth=0.35;

A=zeros(6); A(1,4)=1; A(2,5)=1; A(3,6)=1;
A(4,3)=g; A(4,4)=-Cx; A(6,6)=-Cth;

B=zeros(6,2);
B(5,:)=1/m; B(6,:)=[l/I -l/I];

Cmeas=[1 0 0 0 0 0; 0 1 0 0 0 0];

Aaug=[A,zeros(6,2); -Cmeas,zeros(2,2)];
Baug=[B; zeros(2,2)];
Qx=diag([30 40 180 10 12 12]); Qi=diag([60 60]);
Q=blkdiag(Qx,Qi); R=eye(2)*0.5;
Kaug=lqr(Aaug,Baug,Q,R);
Kx=Kaug(:,1:6); Ki=Kaug(:,7:8);

u_bias=[m*g/2; m*g/2];

x=[0;0.05;0;0;0;0]; ei=[0;0];
X=zeros(N,1); Z=X; TH=X; Xr=X; Zr=X; mass=zeros(N,1);

smoothstep=@(s) max(0,min(1, s.^2 .* (3-2*s)));

for k=1:N
    tk=t(k);

    if tk<start_path_at
        s=smoothstep(tk/start_path_at);
        x_ref=0; z_ref=z_hold*s;
    else
        tau=tk-start_path_at;
        x_ref=r_x*cos(omega*tau);
        z_ref=z_hold+r_z*sin(omega*tau);
    end
    r=[x_ref; z_ref]; Xr(k)=x_ref; Zr(k)=z_ref;

    if ~payload_dropped && tk>=drop_time
        m=m_drone;
        u_bias=[m*g/2; m*g/2];
        B(5,:)=1/m;
        payload_dropped=true;
        payload_pos=[X(k-1);0;Z(k-1)-0.35]; % start hanging under fuselage
        fprintf('Payload dropped at t=%.2f s\n',tk);
    end

    ei=ei+(r - Cmeas*x)*dt;
    u_fb=-(Kx*x+Ki*ei); u=u_bias+u_fb;

    if (tk>=gust_on && tk<=gust_off)
        u=u+[gust_mag; -gust_mag];
    end

    xdd=g*sin(x(3))-Cx*x(4);
    zdd=(u(1)+u(2))/m-g;
    thdd=(l/I)*(u(1)-u(2))-Cth*x(6);
    dx=[x(4);x(5);x(6);xdd;zdd;thdd];
    x=x+dx*dt;

    if payload_dropped && ~isempty(payload_pos)
        payload_pos(3)=payload_pos(3)-g*dt; % fall under gravity
    end

    X(k)=x(1); Z(k)=x(2); TH(k)=x(3); mass(k)=m;
end

rotors=[-l, l; 0,0; 0,0];
box=[-0.08 0.08 0.08 -0.08;
     -0.05 -0.05 0.05 0.05;
      0     0     0     0];

figure('Color','w');
for k=1:round(1/(8*dt)):N
    clf;
    Xc=X(k); Zc=Z(k); th=TH(k);

    RY=[cos(th) 0 sin(th); 0 1 0; -sin(th) 0 cos(th)];
    rotW=RY*rotors+[Xc;0;Zc];
    boxW=RY*box+[Xc;0;Zc];

    plot3(Xr,zeros(size(Xr)),Zr,'g--','LineWidth',1.2); hold on;
    plot3(X(1:k),zeros(1,k),Z(1:k),'k:','LineWidth',1.4);

    plot3(rotW(1,:),rotW(2,:),rotW(3,:),'k-','LineWidth',3);
    fill3(boxW(1,:),boxW(2,:),boxW(3,:),[0.7 0.7 0.7]);

    [cx,cy,cz]=cylinder(0.055,30); cz=cz*0.01;
    surf(cx+rotW(1,1),cy+rotW(2,1),cz+rotW(3,1),'FaceColor','r','EdgeColor','none');
    surf(cx+rotW(1,2),cy+rotW(2,2),cz+rotW(3,2),'FaceColor','b','EdgeColor','none');

    if ~isempty(payload_pos) && payload_pos(3) > 0
        cube_size=0.08;
        [px,py,pz]=ndgrid([-0.5 0.5]*cube_size);
        fill3(payload_pos(1)+[px(1,1,1) px(2,1,1) px(2,2,1) px(1,2,1)], ...
              payload_pos(2)+[py(1,1,1) py(2,1,1) py(2,2,1) py(1,2,1)], ...
              payload_pos(3)+[pz(1,1,1) pz(2,1,1) pz(2,2,1) pz(1,2,1)], ...
              [0.8 0.3 0.3],'FaceAlpha',0.9);
    end

    axis equal; grid on;
    axis([-r_x-0.5 r_x+0.5 -0.3 0.3 0 z_hold+r_z+0.7]);
    xlabel('X'); ylabel('Y'); zlabel('Z');
    title(sprintf('Oval Tracking + Gust + Payload Drop | t = %.1f s',t(k)));
    view(40,20);

    if t(k)>=gust_on && t(k)<=gust_off
        text(0,0.25,z_hold+r_z+0.55,'\leftarrow Disturbance ON','Color',[0.85 0 0],'FontWeight','bold');
    end
    if t(k)>=drop_time
        text(0,-0.25,z_hold+r_z+0.55,'\leftarrow Payload Dropped','Color',[0 0.4 0.8],'FontWeight','bold');
    end
    drawnow;
end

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
