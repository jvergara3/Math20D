clear; clc; cla; clf;
%Math 20D: Final Project
%By Jorge Vergara
%Steady, Level, and Unaccelerated Flight

%Known Parameters:
theta = 0; alpha = 0;

g = 9.81; 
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
% Mass values to simulate
mass = [200000, 263990, 320000];
colors = ['b', 'r', 'g']; % for plotting

figure(1); hold on;
subplot(3,1,1); hold on; grid on;title('Boeing 777:Mass Variation',FontSize=14);
subtitle('Velocity Curve','FontSize',12); ylabel('V [m/s]','FontSize',12)
subplot(3,1,2); hold on; grid on; subtitle('Lift Curve','FontSize',12); ylabel('Lift [N]','FontSize',12)
subplot(3,1,3); hold on; grid on; subtitle('Drag Curve','FontSize',12); ylabel('Drag [N]','FontSize',12); 
xlabel('Time [s]','FontSize',12)
figure(2); hold on; grid on; title('L/D Ratio vs Velocity','FontSize',14); 
xlabel('V [m/s]','FontSize',12); 
ylabel('L/D','FontSize',12);

for i = 1:length(mass)
    m = mass(i);
    W = m*g; 
    M = 0;
    cruise = 0.16;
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
    % Plotting
    label = ['m = ',num2str(mass(i)) 'Kg'];

    figure(1);
    subplot(3,1,1);
    plot(t, V, 'DisplayName', label)

    subplot(3,1,2);
    plot(t, L_plot, 'DisplayName', label)

    subplot(3,1,3);
    plot(t, D, 'DisplayName', label)

    figure(2);
    plot(V, LoD, 'DisplayName', label)
end
% Add legends to each subplot
figure(1);
subplot(3,1,1);  
legend('Location','best','FontSize',14);
subplot(3,1,2); 
legend('Location','best','FontSize',14);
subplot(3,1,3); legend('Location','best','FontSize',14);

figure(2);
legend('Location','best','FontSize',14);