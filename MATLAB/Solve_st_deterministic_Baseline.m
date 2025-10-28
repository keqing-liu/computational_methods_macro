% Solving deterministic steady state for Baseline GKQ model (2012).
 
% Input : the struct of parameters.
% Output:  Deterministic Steady State Values - struct of steady state values.

% This function is called by: "Baseline_deterministic_steadystate.m"

%-------------------------------------------------------------------------

% Keqing Liu, Exeter

% Last update: June, 2016
    
%-------------------------------------------------------------------------

function [ SteadyStates ] = Solve_st_deterministic_Baseline( Parameters )
    
    % Construct the struct of the steady states.
    
    SteadyStates = struct('x',0,'Lambda',0,'re',0,'r',0,'Q',0,'Theta',0,'v',0,'Omega',0,'Phi',0,'mu_s',0,'rk',0,'K',0,'L',0,'q',0,'I',0,'C',0,'Y',0,'N',0,'Z',0,'e',0,'mu_e',0);
    
    % Solve the steady state value of leverage ratio (Phi) by the following inbuilt function.
    
    function [Output_Phi] = calculate_Phi_deterministic_Baseline(temp_Phi) 
               
        
     SteadyStates.r=1/Parameters.beta;

     SteadyStates.x =-Parameters.epsilon/Parameters.kappa;

     SteadyStates.Theta=Parameters.theta*(1+Parameters.epsilon*SteadyStates.x+0.5*Parameters.kappa*SteadyStates.x^2);

     Output_Phi=Parameters.sigma*(SteadyStates.Theta*temp_Phi-Parameters.sigma*SteadyStates.Theta*temp_Phi-1+Parameters.sigma)*temp_Phi+(1-Parameters.sigma)*Parameters.xi*(SteadyStates.Theta*temp_Phi-Parameters.sigma*SteadyStates.Theta*temp_Phi-1+Parameters.sigma+SteadyStates.r*(Parameters.beta*(1-Parameters.sigma)*temp_Phi+Parameters.sigma*SteadyStates.Theta*Parameters.beta*temp_Phi^2))*temp_Phi-(1-Parameters.sigma*SteadyStates.r)*(Parameters.beta*(1-Parameters.sigma)*temp_Phi+Parameters.sigma*SteadyStates.Theta*Parameters.beta*temp_Phi^2);   
        
    end 
    
% Initial guess of Phi (Phi0)

count1 = 1

Phi0 = 5;

% Find the proper solution of Phi_0

 temp_Phi = fzero(@calculate_Phi_deterministic_Baseline,Phi0);
 
while (count1 >20 || (temp_Phi>0 && temp_Phi<10)) 
    
     break
     
     count1 =count1 +1
        
     Phi0 =  0.5+Phi0;    
      
   temp_Phi = fzero(@calculate_Phi_deterministic_Baseline,Phi0);
   
end  

if count1 == 21
    
    display('Warning: solution condition is not satisfied')
    
end    

SteadyStates.Phi =  temp_Phi;

% Find the other steady state values

SteadyStates.Lambda = Parameters.beta;

SteadyStates.re = 1/Parameters.beta;

SteadyStates.r = 1/Parameters.beta;

SteadyStates.Q = 1;

SteadyStates.Theta = Parameters.theta*(1+Parameters.epsilon*SteadyStates.x+0.5*Parameters.kappa*SteadyStates.x^2);

SteadyStates.rk=SteadyStates.r+(SteadyStates.Theta*SteadyStates.Phi-Parameters.sigma*SteadyStates.Theta*SteadyStates.Phi-1+Parameters.sigma)/(SteadyStates.Phi*Parameters.beta*(1-Parameters.sigma)+Parameters.sigma*SteadyStates.Theta*Parameters.beta*SteadyStates.Phi^2);

SteadyStates.v=(1-Parameters.sigma)/(1-Parameters.sigma*(Parameters.beta*SteadyStates.Phi*(SteadyStates.rk-SteadyStates.r)+1));

SteadyStates.Omega=SteadyStates.v;

SteadyStates.mu_s = Parameters.beta*SteadyStates.Omega*(SteadyStates.rk-SteadyStates.r);

SteadyStates.K=((SteadyStates.rk-1+Parameters.delta)*((1-Parameters.beta*Parameters.h)*(1-Parameters.alpha)/Parameters.chi)^((Parameters.alpha-1)/(Parameters.alpha+Parameters.varphi))/Parameters.alpha)^(1/(Parameters.alpha*(1-Parameters.alpha)/(Parameters.varphi+Parameters.alpha)+Parameters.alpha-1));

SteadyStates.L=((1-Parameters.beta*Parameters.h)*(1-Parameters.alpha)/Parameters.chi)^(1/(Parameters.alpha+Parameters.varphi))*SteadyStates.K^(Parameters.alpha/(Parameters.alpha+Parameters.varphi));

SteadyStates.I=Parameters.delta*SteadyStates.K;

SteadyStates.Y=SteadyStates.K^Parameters.alpha*SteadyStates.L^(1-Parameters.alpha);

SteadyStates.C=SteadyStates.Y-Parameters.delta*SteadyStates.K;

SteadyStates.N=(Parameters.sigma*(SteadyStates.rk-SteadyStates.r)*SteadyStates.K+(1-Parameters.sigma)*Parameters.xi*SteadyStates.rk*SteadyStates.K)/(1-Parameters.sigma*SteadyStates.r);

SteadyStates.q=Parameters.alpha*(SteadyStates.L/SteadyStates.K)^(1-Parameters.alpha)/(SteadyStates.re-1+Parameters.delta);

SteadyStates.Z=SteadyStates.C*(1-Parameters.h)-Parameters.chi*SteadyStates.L^(1+Parameters.varphi)/(1+Parameters.varphi);

SteadyStates.mu_e=0;
   
end