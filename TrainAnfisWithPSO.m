function [OptimalParams,NominalParams,FIS] = TrainAnfisWithPSO(Inputs,Targets,...
                                                                                 Epochs,...
                                                                                 nMF,POPsize,nVAR)            
    
    opt_fcm = genfisOptions('FCMClustering');
    opt_fcm.NumClusters = nMF;

    FIS = genfis(Inputs, Targets,opt_fcm);  % Sugeno ==> Linear

    Options = optimoptions('particleswarm');
    Options.Display = 'iter';
    Options.SwarmSize = POPsize;
    Options.MaxIterations = Epochs;

    NominalParams = GetFISParamsForGA(FIS,nMF);

    LBinputs = -1*ones(1,10);
    UBinputs = 1*ones(1,10);

    LBoutputs = -ones(1,10);              % sign(-1) = -1
    UBoutputs = ones(1,10);               % sign(1) = 1

    LB = [LBinputs     LBoutputs];
    UB = [UBinputs    UBoutputs];

    OptimalParams = particleswarm(@(P)CostFunctionGA(P,Inputs,Targets,FIS,nMF),...
                                                                  nVAR,LB,UB,Options);

end