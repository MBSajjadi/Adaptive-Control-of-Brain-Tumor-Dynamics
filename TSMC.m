function [u, Rd, Cd] = TSMC(xHat, RdOld, CdOld, KT, KN, Td, Nd,...
                                           KR, KC,alpha_T,alpha_N,beta_R,beta_C)

    
    %% ----- System parameters (same as plant) -----

    r1 = 1.5;   r2 = 1;    a12 = 1;    a13 = 0.5;    a21 = 1;
    N_T = 0.5;  N_N = 0.1; epsilon = 0.0008;
    k1 = 1;     k2 = 1;    gamma = 0.082;           sigma = 0.9;
    
    %% State extraction

    T = xHat(1);
    N = xHat(2);
    I = xHat(3);
    R = xHat(4);
    C = xHat(5);
    
    %% Sliding surfaces and terminal reaching laws (outer loop)

    eT = T - Td;
    eN = N - Nd;
    sT = eT;
    sN = eN;
    
    muT = -KT * (abs(sT)^alpha_T) * sign(sT);
    muN = -KN * (abs(sN)^alpha_N) * sign(sN);
    
    %% Compute desired virtual controls Rd and Cd

    Cprime = (muT/T) - (muN/(N*epsilon)) ...
             - r1*(1 - T/k1) + a12*N + a13*I ...
             + (r2/epsilon)*(1 - N/k2) - (a21*T)/epsilon;
    
    Yc = Cprime * epsilon / (N_N - epsilon*N_T);
    
    Rd = r1*(1 - T/k1) - a12*N - a13*I - (muT/T) - N_T*Yc;
    Cd = -log(1 - Yc);
    
    %% Approximate derivatives of desired trajectories

    Rdotd = (Rd - RdOld);
    Cdotd = (Cd - CdOld);
    
    %% Inner loop: terminal sliding surfaces for R and C

    eR = R - Rd;
    eC = C - Cd;
    
    alpha_ctrl = gamma*R + Rdotd - KR * (abs(eR)^beta_R) * tanh(eR);
    q_ctrl     = sigma*C + Cdotd - KC * (abs(eC)^beta_C) * tanh(eC);
    
    u = [alpha_ctrl; q_ctrl];

end