
% This file saves the impluse response function of variables under the no-policy regime.

% Notice: Before running this file, please

% (1) Run this after running 'Baseline_GKQ'

% (2) Change the irf parameter in 'Baseline_stochastic.mod'

%-------------------------------------------------------------------------

% Keqing Liu, Exeter

% Last update: June 10th 2016

%-------------------------------------------------------------------------



dynare Baseline_stochastic.mod noclearall

close all

IRF_Baseline_Policy = struct('output',Y_shock1,'capital',K_shock1,'x',x_shock1,'Re',re_shock1,'R',r_shock1,'Q',Q_shock1,'Theta',Theta_shock1,'Phi',Phi_shock1,'Rk',rk_shock1,'nu',v_shock1,'Omega',Omega_shock1,'mu_s',mu_s_shock1,'labour',L_shock1,'investment',I_shock1,'consumption',C_shock1,'N',N_shock1,'mu_e',mu_e_shock1,'D',D_shock1,'e',e_shock1,'tau_e',zeros(40,1),'tau_k',zeros(40,1),'Lambda',Lambda_shock1);
    
save  IRF_Baseline_Policy  IRF_Baseline_Policy
