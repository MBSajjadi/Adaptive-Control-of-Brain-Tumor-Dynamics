function [u,LHAT,eR,eC,signER,signEC] = AdaptiveFXTControl(xHat,Ts,Rd,Cd,...
                                                                                   Rdotd,Cdotd,rhoRC,phiRC,...
                                                                                   LHAT,beta1,beta2)
        
    %{
    %}

    %% Params

    gamma = 0.082;
    sigma = 0.9;

    %% Tracking Errors

    eR = xHat(4) - Rd;
    eC = xHat(5) - Cd;

    %% Adaptive Laws

    LHAT = AdaptiveLawRK4(LHAT,eR,eC,beta1,beta2,rhoRC,phiRC,Ts);

    %% Control signals

     alpha = gamma*xHat(4)+...
                 Rdotd-LHAT(1)*(abs(eR)^rhoRC)*sign(eR)...
                 -(LHAT(2)*abs(eR)^phiRC)*sign(eR);

     q = sigma*xHat(5)+...
                 Cdotd-LHAT(1)*(abs(eC)^rhoRC)*sign(eC)...
                 -(LHAT(2)*abs(eC)^phiRC)*sign(eC);

     signER = sign(eR);
     signEC = sign(eC);

     u = [alpha
              q];

end