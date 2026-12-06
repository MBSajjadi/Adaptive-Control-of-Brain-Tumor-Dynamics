function u = BacksteppingControl(xHat, Td, Nd)
    % Backstepping design leveraging virtual control inputs
    c1 = 2; c2 = 2; % Positive tuning parameters
    
    T = xHat(1); N = xHat(2); I = xHat(3); R = xHat(4); C = xHat(5);
    r1 = 1.5; k1 = 1; a12 = 1; a13 = 0.5; N_T = 0.5;
    
    % Error surface 1
    z1 = T - Td;
    % Virtual control tracking for internal state R
    R_d = (r1*T*(1-T/k1) - a12*N*T - a13*T*I - N_T*(1-exp(-C))*T + c1*z1) / (T + 1e-6);
    
    % Error surface 2
    z2 = R - R_d;
    gamma = 0.082;
    alpha = -c2*z2 - z1*T + gamma*R; % Control input 1
    
    % Decoupled formulation for Chemotherapy (q) based on Normal cells
    z3 = N - Nd;
    q = 0.5*z3 + 0.9*C; % Simplified tracking loop for baseline
    
    u = [alpha; q];
end