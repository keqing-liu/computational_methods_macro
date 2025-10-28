% This is a list of files needed to get the result under the no-policy regime
%
% All the files in the folder are updated.
%
%--------------------------------------------------------------------------
%
% Keqing Liu, Exeter
%
% Last update: June 24th, 2016 
%
%--------------------------------------------------------------------------
%
%
% (1) 'Parameters_settings.m'  
%
%     --- A fuction which sets parameters in the model
%--------------------------------------------------------------------------
%
% (2) 'Solve_st_deterministic_Baseline.m'
% 
%     --- A function which solves the deterministic steady state 
% 
% (3) 'Baseline_deterministic_steadystate.m'
%
%     --- A function which provide steady states to dynare file "Baseline_deterministic.mod".
%
% (4) 'Baseline_deterministic.mod'
%
%     --- A dynare file which solves the model under the baseline model
%
%--------------------------------------------------------------------------
%
% (5) 'Solve_st_stochastic_Baseline.m'
%
%     --- A function which solves the stochastic steady state given the
%     second moments of forward looking variables.
%
% (6) 'Baseline_stochastic.mod'
%
%     --- A dynare file which solves the model with stochastic steady
%     state.
%
%--------------------------------------------------------------------------
%
% (7) 'Baseline_GKQ.m'
%
%     --- A loop file which applies the iteration method to get the
%     stochastic steady state under the baseline model
%
%--------------------------------------------------------------------------

