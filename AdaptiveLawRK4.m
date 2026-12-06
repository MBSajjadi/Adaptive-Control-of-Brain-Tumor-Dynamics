function LHAT = AdaptiveLawRK4(LHAT,eR,eC,beta1,beta2,rho,phi,Ts)

    AdaptiveFunction = @(LHAT) [beta1*(abs(eR)^(1+rho)+abs(eC)^(1+rho))
                                                beta2*(abs(eR)^(1+phi)+abs(eC)^(1+phi))];

   %% RK4 for Solving (Euler might be unstable because of large Ts)

        K1RK = AdaptiveFunction(LHAT);
    
        K2RK = AdaptiveFunction(LHAT+Ts*K1RK/4);
        
        K3RK = AdaptiveFunction(LHAT+(Ts*K1RK/8)+Ts*K2RK/8);
        
        K4RK = AdaptiveFunction(LHAT-Ts*K2RK/2+Ts*K3RK);

        K5RK = AdaptiveFunction(LHAT+3*Ts*K1RK/16+9*Ts*K4RK/16);

        K6RK = AdaptiveFunction(LHAT-3*Ts*K1RK/7+...
                                  2*Ts*K2RK/7+12*Ts*K3RK/7-12*Ts*K4RK/7+8*Ts*K5RK/7);
              
        LHAT = LHAT+(Ts/90)*(7*K1RK + 32*K3RK + 12*K4RK + 32*K5RK+7*K6RK);

end