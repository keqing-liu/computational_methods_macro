% This is the main code to get the risky steady state of Baseline GKQ model

% The main code calls for 
%      (i) deterministic code:
%                   (1) "Parameters_settings.m"
%                   (2) "Baseline_deterministic_steadystate.m"
%                   (3) "Solve_st_deterministic_Baseline.m"
%                   (4) "Baseline_deterministic.mod"
%     (ii) stochastic code:
%                   (1) "Solve_st_stochastic_Baseline.m"
%                   (2) "Baseline_stochastic.mode" run with "noclearall"

% ------------------------------------------------------------------------

% Keqing Liu, Exeter

% Last update: June 2016

% ------------------------------------------------------------------------

% 0. clear everything

clc
clear
close all

% ------------------------------------------------------------------------

%  1. deterministic steady state

dynare Baseline_deterministic.mod

LoopIndex=0;

diff_K=1;

K_1 = 0;
% ------------------------------------------------------------------------

%  2. Stochastic steady state using loop

while LoopIndex<50&&(diff_K>0.000001)
    
    [riskySteadyStates,vRiskySteadyStates_Baseline,~] = Solve_st_stochastic_Baseline(oo_,M_);
    
    diff_K = abs(riskySteadyStates.K - K_1)
    
    dynare Baseline_stochastic.mod noclearall
    
    LoopIndex = LoopIndex+1
    
    K_1 = riskySteadyStates.K;
    
end

[riskySteadyStates,vRiskySteadyStates_Baseline,baselineCovariance] = Solve_st_stochastic_Baseline(oo_,M_);

% ------------------------------------------------------------------------

%  3. Show results

riskySteadyStates
    
%  4. Save steady state vector and covariances for welfare computation

save Baseline_SteadyVec vRiskySteadyStates_Baseline

save Baseline_Covariance baselineCovariance

