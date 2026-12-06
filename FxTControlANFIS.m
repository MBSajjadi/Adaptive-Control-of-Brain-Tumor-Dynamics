function [u,LHAT] = FxTControlANFIS(xHat,Ts,Rd,Cd,...
                                                       Rdotd,Cdotd,rhoRC,phiRC,...
                                                       LHAT,beta1,beta2,...
                                                       FisER,FisEC)
    %% Params

    gamma = 0.082;
    sigma = 0.9;

    %% Tracking Errors

    eR = xHat(4) - Rd;
    eC = xHat(5) - Cd;

    %% Adaptive Laws

    LHAT = AdaptiveLawRK4(LHAT,eR,eC,beta1,beta2,rhoRC,phiRC,Ts);

    %% Control signals

     signER = evalfis(FisER,eR);
     signEC = evalfis(FisEC,eC);

     alpha = gamma*xHat(4)+...
                 Rdotd-LHAT(1)*(abs(eR)^rhoRC)*signER...
                 -(LHAT(2)*abs(eR)^phiRC)*signER;

     q = sigma*xHat(5)+...
                 Cdotd-LHAT(1)*(abs(eC)^rhoRC)*signEC...
                 -(LHAT(2)*abs(eC)^phiRC)*signEC;

     u = [alpha
              q];

end