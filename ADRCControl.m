function [u, z_eso] = ADRCControl(xHat, z_eso, u_prev, Ts)
    % Active Disturbance Rejection Control (First-order ESO loop example)
    % For standalone validation, tracking x(4) [R] and x(5) [C]
    beta01 = 100; beta02 = 300; b0 = 1;
    
    % Channel 1: Radiotherapy Effect
    e1 = xHat(4) - z_eso(1);
    z_eso(1) = z_eso(1) + Ts * (z_eso(2) + b0*u_prev(1) + beta01*e1);
    z_eso(2) = z_eso(2) + Ts * (beta02*e1);
    u_alpha = (-z_eso(2) + 0.1*(0 - xHat(4))) / b0;
    
    % Channel 2: Chemotherapy Effect
    e2 = xHat(5) - z_eso(3);
    z_eso(3) = z_eso(3) + Ts * (z_eso(4) + b0*u_prev(2) + beta01*e2);
    z_eso(4) = z_eso(4) + Ts * (beta02*e2);
    u_q = (-z_eso(4) + 0.1*(0 - xHat(5))) / b0;
    
    u = [u_alpha; u_q];
end