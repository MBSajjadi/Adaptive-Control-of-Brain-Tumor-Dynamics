function FIS = SetFISParamsForGA(FIS,nMF,Params)

    nInputs = numel(FIS.Inputs);
    nOutputs = numel(FIS.Outputs);

     if(FIS.Inputs.mf(1).Type == "gaussmf")
         nParamsMF = 2;
     elseif(FIS.Inputs.mf(1).Type == "trimf")
         nParamsMF = 3;
     end

    for i=1:nInputs
        for j=1:nMF
            FIS.Inputs(i).mf(j).Parameters = Params(1:nParamsMF);
            Params(1:nParamsMF) = [];
        end
    end


    for i=1:nOutputs
        for j=1:nMF
            FIS.Outputs(i).mf(j).Parameters = Params(1:2);      % Sugeno
            Params(1:2) = [];
        end
    end

end