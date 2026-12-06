clc; clear; close all;

%% Global Settings & Time Vector
Ts = 1; tMax = 100; t = 0:Ts:tMax; N_steps = numel(t);
uMax = 1;
L1 = 0.1*diag([1 1 1 1 1]);
L2 = 0.2*diag([1 1 1 1 1]);

ALPHA = 0.8;
BETA = 1.2;
% Define structures to log metrics across 3 modes: 1=Combined, 2=Radio Only, 3=Chemo Only
modes = {'Combined', 'Radio_Only', 'Chemo_Only'};
controllers = {'PID', 'ADRC', 'Backstepping'};

% Preallocate Cost Tables
CostMatrix = struct();
for m = 1:3
    for c = 1:numel(controllers)
        CostMatrix.(modes{m}).(controllers{c}) = 0;
    end
end

%% Run Evaluation Loops
for m_idx = 1:3
    current_mode = modes{m_idx};
    
    for c_idx = 1:numel(controllers)
        current_ctrl = controllers{c_idx};
        
        % State Initializations
        x = zeros(5, N_steps);
        x(:,1) = [0.9 0.5 0.01 0 0]';
        u = zeros(2, N_steps);
        xHat = x;
        
        % Controller internal states
        e_int = [0; 0]; e_prev = [0; 0];
        z_eso = zeros(4,1);
        Rd = zeros(1, N_steps); Cd = zeros(1, N_steps);
        LHAT = [0.1; 0.1];
        
        % Target profiles
        Td = zeros(size(t)); Nd = ones(size(t));
        
        for i = 2:N_steps
            % Observer Mockup (Replace with your actual FixedTimeObserver function)
            xHat(:,i) = FixedTimeObserver(x(:,i-1),xHat(:,i-1),u(:,i-1),Ts,...
                                                  L1,L2,ALPHA,BETA); 
            
            % Step plant dynamics backward variable
            x(:,i) = TummorImmuneDynamics(x(:,i-1), u(:,i-1), Ts);
            
            %% Controller Selection Selector
            switch current_ctrl
                    
                case 'PID'
                    u(:,i) = PIDControl(xHat(:,i), Td(i), Nd(i), e_int, e_prev, Ts);
                    e_prev = [xHat(1,i)-Td(i); xHat(2,i)-Nd(i)];
                    e_int = e_int + e_prev*Ts;
                    
                case 'Backstepping'
                    u(:,i) = BacksteppingControl(xHat(:,i), Td(i), Nd(i));
                    
                case 'ADRC'
                    [u(:,i), z_eso] = ADRCControl(xHat(:,i), z_eso, u(:,i-1), Ts);
                    
                otherwise % Fuzzy / MPC approximations for comparative baseline
                    u(:,i) = [0.8; 0.8]; 
            end
            
            %% Treatment Mode Masking
            if strcmp(current_mode, 'Radio_Only')
                u(2,i) = 0; % Chemotherapy disabled
            elseif strcmp(current_mode, 'Chemo_Only')
                u(1,i) = 0; % Radiotherapy disabled
            end
            
            %% Actuator Saturation
            u(1,i) = max(0,min(uMax,u(1,i)));
            u(2,i) = max(0,min(uMax,u(2,i)));
        end
        
        %% Calculate Objective Cost Function
        % Performance Cost = Weight1*Int(Tumor) + Weight2*Int(Dose_Radio) + Weight3*Int(Dose_Chemo)
        W_T = 10; W_R = 1; W_C = 1;
        tumor_burden = sum(x(1,:)) * Ts;
        radio_dosage = sum(u(1,:)) * Ts;
        chemo_dosage = sum(u(2,:)) * Ts;
        
        Total_Cost = W_T*tumor_burden + W_R*radio_dosage + W_C*chemo_dosage;
        CostMatrix.(current_mode).(current_ctrl) = Total_Cost;
    end
end

% Display performance rankings in command window
disp('Simulation evaluation complete. Generating tabular metrics...');