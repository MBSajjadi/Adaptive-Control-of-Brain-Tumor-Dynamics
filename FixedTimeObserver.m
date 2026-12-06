function xHat = FixedTimeObserver(x,xHat,u,Ts,L1,L2,ALPHA,BETA)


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

        %% Error Dynamics
    
        e = x - xHat;
    
        %% OBserver Dynamics
    
        xHatDOT = @(x) [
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
    ] + ...
            L1*(abs(e).^ALPHA).*sign(e)+L2*(abs(e).^BETA).*sign(e);
    
        %% Estimate States
    
        K1RK = xHatDOT(xHat);
    
        K2RK = xHatDOT(xHat+Ts*K1RK/4);
        
        K3RK = xHatDOT(xHat+(Ts*K1RK/8)+Ts*K2RK/8);
        
        K4RK = xHatDOT(xHat-Ts*K2RK/2+Ts*K3RK);

        K5RK = xHatDOT(xHat+3*Ts*K1RK/16+9*Ts*K4RK/16);

        K6RK = xHatDOT(xHat-3*Ts*K1RK/7+...
                                  2*Ts*K2RK/7+12*Ts*K3RK/7-12*Ts*K4RK/7+8*Ts*K5RK/7);
        
        
        xHat = xHat+(Ts/90)*(7*K1RK + 32*K3RK + 12*K4RK + 32*K5RK+7*K6RK);

end