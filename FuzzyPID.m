function [u,Rd,Cd] = FuzzyPID(xHat,xHatOld,RdOld,CdOld,Kp,Kd)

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

    eT = 0-xHat(1);
    eN = 1-xHat(2);

    eTprevious = 0-xHatOld(1);
    eNprevious = 1-xHatOld(2);

    muT = Kp(1)*eT+Kd(1)*(eT-eTprevious);
    muN = Kp(2)*eN+Kd(2)*(eN-eNprevious);

    %% Desired Signals

    Cprime = (muT/(T))-(muN/(N*epsilon))...
                    -r1*(1-T/k1)+a12*N+a13*I+(r2/epsilon)*(1-N/k2)-(a21*T)/epsilon;

    Yc = Cprime*epsilon/(N_N-epsilon*N_T);

    Rd = r1*(1-T/k1)-a12*N-a13*I-(muT/(T))-N_T*Yc;

    Cd = -log(1-Yc);

    Rdotd = (Rd-RdOld);
    Cdotd = (Cd-CdOld);

    %% Tracking Errors

    eR = Rd-xHat(4);
    eC = Cd-xHat(5);

    gamma = 0.082;
    sigma = 0.9;

    eDotR = Rdotd + gamma*xHat(4);
    eDotC = Cdotd + sigma*xHat(5);

    %% Control Signals

     alpha = Kp(3)*eR+Kd(3)*eDotR;

     q = Kp(4)*eC+Kd(4)*eDotC;

     u = [alpha
              q];

end