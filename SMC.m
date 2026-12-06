function [u,Rd,Cd] = SMC(xHat,RdOld,CdOld,Ts,KT,KN,Td,Nd,KR,KC)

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

    sT = eT;
    sN = eN;

    muT = -KT*tanh(sT);
    muN = -KN*tanh(sN);

    %% Desired Signals

    Cprime = (muT/(T))-(muN/(N*epsilon))...
                    -r1*(1-T/k1)+a12*N+a13*I+(r2/epsilon)*(1-N/k2)-(a21*T)/epsilon;

    Yc = Cprime*epsilon/(N_N-epsilon*N_T);

    Rd = r1*(1-T/k1)-a12*N-a13*I-(muT/(T))-N_T*Yc;

    Cd = -log(1-Yc);

    Rdotd = (Rd-RdOld)/Ts;
    Cdotd = (Cd-CdOld)/Ts;

    gamma = 0.082;
    sigma = 0.9;

    %% Tracking Errors

    eR = xHat(4) - Rd;
    eC = xHat(5) - Cd;

    %% Control Signals

     alpha = gamma*xHat(4)+...
                 Rdotd-KR*tanh(eR);

     q = sigma*xHat(5)+...
                 Cdotd-KC*tanh(eC);

     u = [alpha
              q];

end