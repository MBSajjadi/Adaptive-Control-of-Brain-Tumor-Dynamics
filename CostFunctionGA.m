function [J, OptimalFIS] = CostFunctionGA(Params,Inputs,Targets,FIS,nMF)

    if(size(Inputs,2)~=1)
        Inputs = Inputs(:,1:end-1);
    end
    
    FIS = SetFISParamsForGA(FIS,nMF,Params);
    ANFISOutput = evalfis(FIS,Inputs); 

    Error = Targets - ANFISOutput;
    MSE = mean(Error(:).^2);
    
    J = sqrt(MSE);
    OptimalFIS = FIS;

end