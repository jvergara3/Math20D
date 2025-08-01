clear; clc; cla; clf;
%Math 20D: Final Project
%By Jorge Vergara
%Steady, Level, and Unaccelerated Flight

%Known Parameters:
theta = 0; alpha = 0;

m = 263990;
g = 9.81; W = m*g; 
rc = 926;
S = 427.8;
p = 0.3648;
%Mach Number and Drag Model:
syms V CL;
cruise = 0.16;
Ma = 0.84;
M = 0;
%Know Mach Number at cruise, iterative process until velocity at cruise
%gives M=0.84
while M < Ma
    cruise = cruise + 0.001;
    T = cruise*(2*371871.32704);     
    CD = 0.03;
    %Equation of Motion:
    %dV_dt = (T*cosd(alpha) - D - W*sind(theta))/m;
    %V = sqrt((L + T*sind(theta) - W*cosd(theta))*rc*m);
    %In Static performance, acceleration is 0, so T=D, and L=W:
    find = @(V) (T*cosd(alpha) - 0.5*p*V^2*CD*S - W*sind(theta))/m;
    V_guess = 100;
    V_1 = fzero(find, V_guess);
    M = V_1/295.07;
end

%Now that we know Velocity at cruise, lets simulate DV/Dt:
dV_dt = @(t,V) (T*cosd(alpha) - 0.5*p*V^2*CD*S - W*sind(theta))/m;
V_0 = 50;
tspan = [0 1500];
[t,V] = ode45(dV_dt, tspan, V_0);

CL = @(V) (2*W)/(p*V.^2*S);
L = 0.5*p*V.^2 *CL(V)*S; 
L_plot = L(:,end);
D = 0.5*p*V.^2*CD*S;
LoD = L_plot/D;
LoD = LoD(:,end);

figure(1);
subplot(3,1,1);
plot(t,V)
yline(V_1,'r--')
ylabel('Velocity [m/s]',Fontsize=12)
ylim([0 260])
title('Boeing 777: Flight Performance',Fontsize=14)
subtitle('Velocity vs Time',FontSize=12)
legend('Take-off to Cruise', 'Cruise Velocity', Location='best',Fontsize=14)
grid on

subplot(3,1,2);
plot(t,L_plot);
yline(W,'r--')
ylabel('Lift [N]',Fontsize=12)
subtitle('Lift over time','FontSize',12)
legend('Take-off to Cruise','Cruise Lift = W', Location='best',Fontsize=14)
grid on

subplot(3,1,3);
plot(t,D);
yline(T,'r--');
subtitle('Drag over Time')
ylabel('Drag [N]',Fontsize=12)
xlabel('Time [Seconds]',Fontsize=12)
legend('Take-off to Cruise','Cruise Drag = T', Location='best',Fontsize=14)
grid on

% Second figure: L/D vs Velocity
figure(2);
plot(V, LoD);
xlabel('Velocity [m/s]',Fontsize=12)
ylabel('L/D Ratio',Fontsize=12)
title('Lift-to-Drag Ratio vs Velocity',Fontsize=14)
grid on