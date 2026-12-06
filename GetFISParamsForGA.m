function Params = GetFISParamsForGA(FIS,nMF)
    
    %{
            Assuming uniform number of Mfs for all Inputs and Outputs
    %}

    Params = [];
    nInputs = numel(FIS.Inputs);
    nOutputs = numel(FIS.Outputs);

    for i=1:nInputs
        for j=1:nMF

            Params = [Params FIS.Inputs(i).mf(j).Parameters];

        end
    end

    for i=1:nOutputs
        for j=1:nMF

            Params = [Params FIS.Outputs(i).mf(j).Parameters];

        end
    end


end