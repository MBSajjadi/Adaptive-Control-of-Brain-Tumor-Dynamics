function x = TummorImmuneDynamics(x,u,Ts)
    
    %{
        TNIRC System Dynamics
    %}

%% Parameters

    r1 = 1.5;
    r2 = 1;
    r3 = 0.01;
    a12 = 1;
    a13 = 0.5;
    a21 = 1;
    a31 = 1;
    N_T = 0.5;
    N_N = 0.1;
    N_I = 0.2;
    epsilon = 0.0008;
    d3 = 0.2;
    k1 = 1;
    k2 = 1;
    k3 = 0.3;
    gamma = 0.082;
    sigma = 0.9;

    %% Dynamics

    T = x(1);
    N = x(2);
    I = x(3);
    R = x(4);
    C = x(5);

    alpha = u(1);
    q = u(2);

    %% State Space

    xDot = [r1*T*(1-T/k1)-a12*N*T-a13*T*I-N_T*(1-exp(-C))*T-R*T
                r2*N*(1-N/k2)-a21*N*T-N_N*(1-exp(-C))*N-epsilon*R*N
                (r3*T*I/(T+k3))-a31*T*I-d3*I-N_I*(1-exp(-C))*I
                -gamma*R+alpha
                -sigma*C+q];

    %% System Function Handle

    XDOT = @(x) [
    % dT/dt - Tumor cells
    x(1)*(1 - x(1)/k1)*r1 - a12*x(2)*x(1) - a13*x(1)*x(3) - N_T*(1 - exp(-x(5)))*x(1) - x(4)*x(1);

    % dN/dt - Normal/Healthy cells
    x(2)*(1 - x(2)/k2)*r2 - a21*x(2)*x(1) - N_N*(1 - exp(-x(5)))*x(2) - epsilon*x(4)*x(2);
    
    % dI/dt - Immune cells
    (r3*x(1)*x(3)/(x(1) + k3)) - a31*x(1)*x(3) - d3*x(3) - N_I*(1 - exp(-x(5)))*x(3);
    
    % dR/dt - Radiotherapy effect
    -gamma*x(4) + u(1);
    
    % dC/dt - Chemotherapy effect
    -sigma*x(5) + u(2)
];

    %% RK5 

        K1RK = xDot;
    
        K2RK = XDOT(x+Ts*K1RK/4);
        
        K3RK = XDOT(x+(Ts*K1RK/8)+Ts*K2RK/8);
        
        K4RK = XDOT(x-Ts*K2RK/2+Ts*K3RK);

        K5RK = XDOT(x+3*Ts*K1RK/16+9*Ts*K4RK/16);

        K6RK = XDOT(x-3*Ts*K1RK/7+...
                                  2*Ts*K2RK/7+12*Ts*K3RK/7-12*Ts*K4RK/7+8*Ts*K5RK/7);
              
        x = x+(Ts/90)*(7*K1RK + 32*K3RK + 12*K4RK + 32*K5RK+7*K6RK);

end