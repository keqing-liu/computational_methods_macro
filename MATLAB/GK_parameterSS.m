%--------------------------------------------------------------------------

% This file is for calibrating the steady state values and parameters

% input: monetary policy parameters, (convenient when we change these parameters when running loop)

% KL

%--------------------------------------------------------------------------

function [ParametersOut, SteadyStatesOut] = GK_parameterSS()

    ParametersOut   = struct('vvarphi',0,'bbeta',0,'cchi',0,'h',0,'ddelta',0,'aalpha',0,'eepsilon',0,'ssigma',0,'oomega',0,'Ttheta',0, 'ttheta',0,'b_r',0,'b_Infl',0,'b_Y',0,'stderr_e_A',0,'stderr_e_crisis',0,'rrho_A',0,'rrho_crisis',0);
    
    SteadyStatesOut = struct('Y_ss',0,'K_ss',0,'I_ss',0,'C_ss',0,'L_ss',0,'mc_ss',0,'Llambda_ss',0,'pphi_ss',0,'N_ss',0,'q_ss',0,'Oomega_ss',0,'mmus_ss',0,'nnu_ss',0,'r_ss',0,'rk_ss',0,'z_ss',0,'w_ss',0,'G_ss',0,'vvarrho_ss',0, 'Uc_ss',0,'utility',0);
    
      % Parameters for other sectors 
    
      % (1) vvarphi   ------ inverse of Frisch labor elasticity, 0.3
      % (2) h         ------ habit parameter,  0.8
      % (3) bbeta     ------ time discount factor of households, 0.99
      % (4) cchi      ------ parameter of labour disutility, target: Labor = 0.3
      % (5) ddelta    ------ physical capital depreciation rate, 0.025
      % (6) aalpha    ------ Cobb-Douglas production function parameter, 1/3
      % (7) eepsilon  ------ elasticity of demand
      
      % Parameters for the banking sector
      
      % (8)  ssigma  ------ survival rate of banks
      % (9)  oomega   ------ initial net worth of new bankers
      % (10) Ttheta   ------ moral hazard: fraction of diversion

      % Parameters for monetary policy
      
      % (11) b_r      ------ response to the laggeg term of interest rate
      % (12) b_Infl   ------ response to inflation
      % (13) b_Y      ------ response to output
      
      % parameters for exogenous shocks
    
      % (14) rrho_A        ------ persistence parameter of TFP shock 
      % (15) rrho_crisis   ------ persistence parameter of financial shock 
      % (16) stderr_e_A    ------ standard dev. of e_A
      % (17) stderr_e_crisis  ------ standard dev. of e_crisis
    
      %------------------------------------------------------------------------
      
      % Steady State values
      
      % (1) Y_ss      ------ output
      % (2) K_ss      ------ capital
      % (3) I_ss      ------ investment
      % (4) C_ss      ------ consumption
      % (5) L_ss      ------ labor
      % (7) Llambda_ss------ stochastic discount factor
      % (8) pphi_ss   ------ leverage ratio
      % (11) N_ss    ------ net worth
      % (12) D_ss     ------ bank deposits
      % (13) q_ss     ------ asset prices
      % (15) Oomega_ss------ shadow prices of net worth
      % (16) mmu_ss   ------ shadow price 
      % (17) nnu_ss   ------ shadow price
      % (18) r_ss     ------ contractual rate of deposits
      % (19) rk_ss   ------  expected return of investment project
      
      % (20) mc_ss     ------ real marginal cost of production
      
      %------------------------------------------------------------------------
      
      % First, some parameter values in the banking sector
    
      % time discount factor (bbeta) and risk aversion (ssigma) to be conventional in literature
    
    ParametersOut.bbeta = 0.99;
    
    SteadyStatesOut.Llambda_ss = ParametersOut.bbeta;
    
    SteadyStatesOut.r_ss = 1/ParametersOut.bbeta;
    
    % we choose Ttheta and ssigma to target:
    
    % (1) annual basis points around 100.

    creditSpread = 0.0025;
    
    SteadyStatesOut.rk_ss = SteadyStatesOut.r_ss + creditSpread;
    
    % (2) bank leverage to be 4 or 6.
    
    SteadyStatesOut.pphi_ss = 6;  

    % given pphi, r and rk in steady state we can calculate:
    
    % the parameter ssigma to satisfy target of leverage and credit spread
    
    ParametersOut.ssigma = 0.975;

    ParametersOut.oomega  = (1 - ParametersOut.ssigma *( creditSpread *SteadyStatesOut.pphi_ss + SteadyStatesOut.r_ss))/SteadyStatesOut.pphi_ss;
    
    % calculate ss of Oomega, mmu1, and mmu2
    
    SteadyStatesOut.Oomega_ss = (1 - ParametersOut.ssigma)/(1 - ParametersOut.ssigma*((ParametersOut.bbeta*SteadyStatesOut.rk_ss -1 )*SteadyStatesOut.pphi_ss + 1));
    
%    SteadyStatesOut.mmu1_ss =  ParametersOut.bbeta*SteadyStatesOut.Oomega_ss*SteadyStatesOut.rk_ss;
    
    SteadyStatesOut.nnu_ss =  SteadyStatesOut.Oomega_ss;
    
    SteadyStatesOut.mmus_ss = ParametersOut.bbeta*SteadyStatesOut.Oomega_ss*SteadyStatesOut.rk_ss - SteadyStatesOut.nnu_ss;

    % the parameter Ttheta to satisfy target of leverage and credit spread
    
    ParametersOut.Ttheta =  SteadyStatesOut.nnu_ss/SteadyStatesOut.pphi_ss + SteadyStatesOut.mmus_ss;
    
    SteadyStatesOut.vvarrho_ss =  (SteadyStatesOut.rk_ss - SteadyStatesOut.r_ss)*SteadyStatesOut.pphi_ss +  SteadyStatesOut.r_ss;
    
    % we choose conventional parameter values for real sectors
  
    ParametersOut.vvarphi = 1;
    
    ParametersOut.h   = 0.8;

    ParametersOut.ddelta = 0.025;
    
    ParametersOut.aalpha = 1/3;

    ParametersOut.eepsilon = 6; % mark-up 20%

    ParametersOut.ttheta  = 0.75; % price stickiness
    
    % the inverse of price mark up
    
    SteadyStatesOut.mc_ss = (ParametersOut.eepsilon - 1)/ParametersOut.eepsilon;
    
    SteadyStatesOut.q_ss = 1;
    
    % rental rate of capital
    
    SteadyStatesOut.z_ss = SteadyStatesOut.rk_ss - 1 + ParametersOut.ddelta;
    
    % target ss labor to be 0.3
    
    SteadyStatesOut.L_ss = 0.3;
    
    % ss physical capital
    
    SteadyStatesOut.K_ss = SteadyStatesOut.L_ss / (SteadyStatesOut.z_ss/(ParametersOut.aalpha*SteadyStatesOut.mc_ss))^(1/(1 - ParametersOut.aalpha));
    
    SteadyStatesOut.N_ss = SteadyStatesOut.K_ss/ SteadyStatesOut.pphi_ss; % bank net worth
    
    SteadyStatesOut.I_ss = ParametersOut.ddelta*SteadyStatesOut.K_ss; % investment
    
    SteadyStatesOut.Y_ss = SteadyStatesOut.K_ss^ParametersOut.aalpha * SteadyStatesOut.L_ss^(1 - ParametersOut.aalpha); % output
    
    SteadyStatesOut.G_ss = 0.2 * SteadyStatesOut.Y_ss;
    
    SteadyStatesOut.C_ss = SteadyStatesOut.Y_ss - SteadyStatesOut.I_ss - SteadyStatesOut.G_ss; % consumption
    
    SteadyStatesOut.Uc_ss = (1 - ParametersOut.bbeta*ParametersOut.h)/(1 - ParametersOut.h)/SteadyStatesOut.C_ss;
    
    % the parameter cchi to achieve the target labor ss 0.3,
    
    ParametersOut.cchi = (1 - ParametersOut.aalpha)*SteadyStatesOut.mc_ss*SteadyStatesOut.Y_ss*SteadyStatesOut.Uc_ss/(SteadyStatesOut.L_ss^(1+ParametersOut.vvarphi));
    
    SteadyStatesOut.w_ss = (1 - ParametersOut.aalpha) * SteadyStatesOut.mc_ss * ( SteadyStatesOut.K_ss /SteadyStatesOut.L_ss)^ParametersOut.aalpha;
    
    % SteadyStatesOut.D_ss = SteadyStatesOut.q_ss * SteadyStatesOut.K_ss - SteadyStatesOut.N_ss; % deposits
    
    % Policy parameters
    
    ParametersOut.b_r = 0.8;
    
    % persistenceR;
    
    ParametersOut.b_Infl = 1.5;
    
    % responseInfl;
    
    ParametersOut.b_Y = 0.125;
    
    % responseY;
    
    SteadyStatesOut.utility = log((1 - ParametersOut.h)*SteadyStatesOut.C_ss) - ParametersOut.cchi*SteadyStatesOut.L_ss^(1 + ParametersOut.vvarphi)/(1 + ParametersOut.vvarphi);
    
    % ParametersOut.stderr_exo = [0.0068 0;0 0.0081];
    
    ParametersOut.stderr_e_A = 0.0068;
    
    ParametersOut.stderr_e_crisis = 0.0081;
    
    ParametersOut.rrho_A = 0.95;
    
    ParametersOut.rrho_crisis = 0.35;
    
    end
    
    