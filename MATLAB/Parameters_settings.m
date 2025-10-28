% This function is to initialize the parameter values for GKQ model.

    % PURPOSE: define struct of parameters
    
    % INPUT: None
    
    % OUTPUT: Struct of Parameters

% Called by:   (1) "Solve_st_deterministic_Baseline.m"

%              (2) "Solve_st_stocastic_Baseline.m"

%              (3) "Baseline_deterministic_steadystate.m"

%-------------------------------------------------------------------------

% Keqing Liu, Exeter

% Last update: June 2016

%-------------------------------------------------------------------------

function [ ParametersOut ] = Parameters_settings()

     ParametersOut = struct('gamma',2,'beta',0.99,'alpha',0.33,'delta',0.025,'chi',0.25,'h',0.75,'varphi',1/3,'sigma',0.9685,'xi',0.0289,'theta',0.264,'epsilon', -1.21,'kappa',13.41);
    
     
     % Descriptions of parameters
     
     %   gamma   --  risk aversion
     %   beta    --  time discount factor
     %   alpha   --  production function share of capital
     %   delta   --  phyisical depreciation rate 
     %   chi     --  disutility parameter of labour supply
     %   h       --  habit parameter in utility function
     %   varphi  --  labour elasticity
     %   sigma   --  bank survival rate
     %   xi      --  fraction of capital for new banker start-up
     %   theta   --  banker fraction of diversion parameters constant
     %   epsilon --  banker fraction of diversion parameters linear
     %   kappa   --  banker fraction of diversion parameters quadratic
    
    
end