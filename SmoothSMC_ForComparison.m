% Fixed-time sliding mode controller for TNIRC system
clear; close all; clc;

%% Parameters
r1 = 1.5;  r2 = 1;  r3 = 0.01;
a12 = 1;   a13 = 0.5; a21 = 1; a31 = 1;
N_T = 0.5; N_N = 0.1; N_I = 0.2;
epsilon = 0.0008;
d3 = 0.2;
k1 = 1;    k2 = 1;    k3 = 0.3;
gamma = 0.082; sigma = 0.9;

%% Controller parameters (fixed-time sliding mode)
% Sliding surface: p>1, 0<q<1
p1 = 2;   q1 = 0.8;   lam11 = 1; lam12 = 1;
p2 = 2;   q2 = 0.8;   lam21 = 1; lam22 = 1;
% Reaching law: m>1, 0<n<1
m  = 2;   n  = 0.8;   K1 = 1;  K2 = 1;

% Fixed-time settling bounds (theoretical)
T_s  = 1/(K1*2^((m-1)/2)*(m-1)/2) + 1/(K2*2^((n-1)/2)*(1-n)/2);
T_eT = 1/(lam11*(p1-1)) + 1/(lam12*(1-q1));
T_eN = 1/(lam21*(p2-1)) + 1/(lam22*(1-q2));
fprintf('Theoretical max settling time: %.2f\n', T_s + max(T_eT, T_eN));

%% Simulation settings
tspan = [0 100];
x0    = [1.0;  0.1;  0.2;  0;  0]; % [T; N; I; R; C]

%% Simulate
[t, x] = ode45(@(t,x) closedLoop(t,x,...
    r1,r2,r3,a12,a13,a21,a31,N_T,N_N,N_I,epsilon,d3,k1,k2,k3,gamma,sigma,...
    p1,q1,lam11,lam12,p2,q2,lam21,lam22,m,n,K1,K2), tspan, x0);

%% Plot results
T = x(:,1); N = x(:,2); I = x(:,3); R = x(:,4); C = x(:,5);
alpha = zeros(size(t)); q = alpha;
for i = 1:length(t)
    [~, u] = closedLoop(t(i), x(i,:)',...
        r1,r2,r3,a12,a13,a21,a31,N_T,N_N,N_I,epsilon,d3,k1,k2,k3,gamma,sigma,...
        p1,q1,lam11,lam12,p2,q2,lam21,lam22,m,n,K1,K2);
    alpha(i) = u(1);
    q(i)     = u(2);
end

figure;
subplot(3,2,1); plot(t, T); ylabel('T'); title('Tumor cells');
subplot(3,2,2); plot(t, N); ylabel('N'); title('Normal cells');
subplot(3,2,3); plot(t, I); ylabel('I');
subplot(3,2,4); plot(t, R); ylabel('R');
subplot(3,2,5); plot(t, C); ylabel('C');
subplot(3,2,6); plot(t, alpha, t, q); legend('\alpha','q'); ylabel('Control');

figure;
eT = T; eN = N - 1;
subplot(2,1,1); plot(t, eT); ylabel('e_T'); title('Tracking errors');
subplot(2,1,2); plot(t, eN); ylabel('e_N'); xlabel('Time');

% -----------------------------------------------------------------
function [dx, u] = closedLoop(t, x,...
    r1,r2,r3,a12,a13,a21,a31,N_T,N_N,N_I,epsilon,d3,k1,k2,k3,gamma,sigma,...
    p1,q1,lam11,lam12,p2,q2,lam21,lam22,m,n,K1,K2)

    T = x(1); N = x(2); I = x(3); R = x(4); C = x(5);
    
    % Desired values
    Td = 0; Nd = 1;
    eT = T - Td;
    eN = N - Nd;
    
    % Common sub‑expressions
    expC = exp(-C);
    one_expC = 1 - expC;
    
    % First derivatives
    f_T = r1*T*(1 - T/k1) - a12*N*T - a13*T*I - N_T*one_expC*T;
    f_N = r2*N*(1 - N/k2) - a21*N*T - N_N*one_expC*N;
    
    Tdot = f_T - R*T;
    Ndot = f_N - epsilon*R*N;
    Idot = (r3*T*I/(T+k3)) - a31*T*I - d3*I - N_I*one_expC*I;
    
    % Partial derivatives of f_T, f_N
    % f_T = T * A_T
    A_T = r1*(1 - T/k1) - a12*N - a13*I - N_T*one_expC;
    df_T_dT = A_T + T*(-r1/k1);
    df_T_dN = -a12*T;
    df_T_dI = -a13*T;
    df_T_dC = -N_T*T*expC;
    
    % f_N = N * B_N
    B_N = r2*(1 - N/k2) - a21*T - N_N*one_expC;
    df_N_dN = B_N + N*(-r2/k2);
    df_N_dT = -a21*N;
    df_N_dC = -N_N*N*expC;
    
    % Cdot without q (for drift terms)
    Cdot_drift = -sigma*C;
    
    % Drift of f_T and f_N (excluding q)
    df_T_drift = df_T_dT*Tdot + df_T_dN*Ndot + df_T_dI*Idot + df_T_dC*Cdot_drift;
    df_N_drift = df_N_dN*Ndot + df_N_dT*Tdot + df_N_dC*Cdot_drift;
    
    % Complete F1, F2 (excluding alpha and q)
    F1_no_alpha_no_q = df_T_drift + gamma*R*T - R*Tdot;
    F2_no_alpha_no_q = df_N_drift + epsilon*gamma*R*N - epsilon*R*Ndot;
    
    % Sliding surfaces
    s1 = Tdot + lam11 * abs(eT)^p1 * sign(eT) + lam12 * abs(eT)^q1 * sign(eT);
    s2 = Ndot + lam21 * abs(eN)^p2 * sign(eN) + lam22 * abs(eN)^q2 * sign(eN);
    
    % Phi1, Phi2
    pow1a = lam11 * p1 * abs(eT)^(p1-1) * Tdot;
    pow1b = lam12 * q1 * abs(eT)^(q1-1) * Tdot;
    pow2a = lam21 * p2 * abs(eN)^(p2-1) * Ndot;
    pow2b = lam22 * q2 * abs(eN)^(q2-1) * Ndot;
    
    % Handle possible singularities at origin (eT=0, Tdot=0)
    if isnan(pow1a), pow1a = 0; end
    if isnan(pow1b), pow1b = 0; end
    if isnan(pow2a), pow2a = 0; end
    if isnan(pow2b), pow2b = 0; end
    
    Phi1 = F1_no_alpha_no_q + pow1a + pow1b;
    Phi2 = F2_no_alpha_no_q + pow2a + pow2b;
    
    % Decoupling matrix D
    D = -[ T,        N_T*T*expC;
           epsilon*N, N_N*N*expC ];
       
    % Reaching law terms
    reach1 = K1 * abs(s1)^m * sign(s1) + K2 * abs(s1)^n * sign(s1);
    reach2 = K1 * abs(s2)^m * sign(s2) + K2 * abs(s2)^n * sign(s2);
    
    % Compute control law (avoid division by zero)
    tol = 1e-6;
    if abs(det(D)) < tol
        u = [0; 0];
    else
        u = D \ ( -[Phi1; Phi2] - [reach1; reach2] );
    end
    
    u(1) = max(0,min(1,u(1)));
    u(2) = max(0,min(1,u(2)));

    alpha = u(1);
    q     = u(2);

    % State derivatives
    dT = Tdot;
    dN = Ndot;
    dI = Idot;
    dR = -gamma*R + alpha;
    dC = -sigma*C + q;
    
    dx = [dT; dN; dI; dR; dC];
end