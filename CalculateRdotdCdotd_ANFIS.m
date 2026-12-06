function [Rd,Cd,Rdotd,Cdotd] = ...
                CalculateRdotdCdotd_ANFIS(xHat,RdOld,CdOld,Ts,...
                                                 K1T,K2T,K1N,K2N,...
                                                 Td,Nd,rhoT,phiT,...
                                                 rhoN,phiN,...
                                                 FisET,FisEN)
    %% pARAMeters

    r1 = 1.5;
    r2 = 1;
    a12 = 1;
    a13 = 0.5;
    a21 = 1;
    N_T = 0.5;
    N_N = 0.1;
    epsilon = 0.0008;
    k1 = 1;
    k2 = 1;

    %% Dynamics

    T = xHat(1);
    N = xHat(2);
    I = xHat(3);

    eT = xHat(1) - Td;
    eN = xHat(2) - Nd;

    %% ANFIS Output

    signET = evalfis(FisET,eT);
    signEN = evalfis(FisEN,eN);

    %% Reaching Law

    muT = -K1T*(abs(eT)^rhoT)*signET-K2T*(abs(eT)^phiT)*signET;
    muN = -K1N*(abs(eN)^rhoN)*signEN-K2N*(abs(eN)^phiN)*signEN;

    %% Desired signals

    Cprime = (muT/(T))-(muN/(N*epsilon))...
                    -r1*(1-T/k1)+a12*N+a13*I+...
                    (r2/epsilon)*(1-N/k2)-(a21*T)/epsilon;

    Yc = Cprime*epsilon/(N_N-epsilon*N_T);

    Cd = -log(1-Yc);
    Rd = (r2/epsilon)*(1-N/k2)-(a21*T)/epsilon-(muN/(epsilon*N))-(N_N/epsilon)*Yc;

    Rdotd = (Rd-RdOld)/Ts;
    Cdotd = (Cd-CdOld)/Ts;

end