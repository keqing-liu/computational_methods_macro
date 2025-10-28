% This function solves the risky steady state of Baseline GKQ model

% Input: dynare output "oo_" and "M_".
% Output: (1) struct of risky steady state values given the second
%             moments "riskySteadyStates"
%         (2) vector of risky steady states
%         (3) struct of covariances needed for welfare calculation

%-------------------------------------------------------------------------

% The function calls:        (1) "Parameters_settings.m"

%       is called by:        (2) "Baseline_GKQ.m"

%-------------------------------------------------------------------------

% Keqing Liu, Exeter

% Last update: June 2016

%-------------------------------------------------------------------------

function [ riskySteadyStates,vRiskySteadyStates,baselineCovariance] = Solve_st_stochastic_Baseline(oo_,M_)

% The order of variables is consistent with "Baseline_deterministic.mod"

% and "Baseline_stochastic.mod".

% The following part computes the second moments of relevant
% forward-looking variables

C_0=oo_.dr.order_var;

A_1=[C_0 oo_.dr.ghx];

A_2=sortrows(A_1);

A_2(:,1)=[];

n_pr=columns(A_2);

k1 = find(oo_.dr.kstate(:,2) <= M_.maximum_lag+1);

klag = oo_.dr.kstate(k1, [1,2]);

state = [ oo_.dr.order_var(klag(:,1)), klag(:,2)-M_.maximum_lag-2 ];

state1=state(:,1);

A_sm=A_2(state1,:);

C_0=oo_.dr.order_var;

B_1=[C_0 oo_.dr.ghu];

B_2=sortrows(B_1);

B_2(:,1)=[];

B_sm=B_2(state1,:);

C1=A_sm;

var_shock1=4.761e-05; 

D_1=B_sm*var_shock1*B_sm';

S_1_0=zeros(n_pr,n_pr);

S_1=D_1;

H_1=C1;

t0=0;

while max(max(abs(S_1-S_1_0)))>0.0000000000000000000000000001;
    
     S_1_0=S_1;
     
     S_1=S_1_0+H_1*S_1_0* H_1';
     
     H_1=H_1^2;
     
     t0=t0+1;
                                    
end;

COV=A_2*S_1*A_2'+B_2*var_shock1*B_2';

COV2=B_2*var_shock1;

% Take all the variance and covariance needed for risky steady states.

cov_OmegaLambda=COV(12,3); % Omega (12) and Lambda  (3)

cov_reLambda=COV(5,3); %re is at 5

cov_reOmega=COV(5,12);

cov_rkLambda=COV(10,3); % rk at 10

cov_rkOmega=COV(10,12);

var_z=COV(2,2); % z is at number 2

var_I=COV(16,16); % I is at number 16

cov_ILambda=COV(16,3);

cov_z1z2=COV(2,22);

var_z2=COV(22,22);

var_L=COV(15,15); 

cov_Qshock1=COV2(7);

cov_qshock1=COV2(20);

cov_Lshock1=COV2(15);

% The end of the covariance matrix.

% building the struct of new steady states, keeping the order of variables.

riskySteadyStates = struct('Y',0,'z',1,'Lambda',0,'x',0,'re',0,'r',0,'Q',0,'Theta',0,'Phi',0,'rk',0,'v',0,'Omega',0,'mu_s',0,'K',0,'L',0,'I',0,'C',0,'N',0,'q',0,'Z',0,'mu_e',0,'mus_xmue',0,'e',0,'D',0,'re2',0,'rk2',0);

% Parameter settings

Parameters = Parameters_settings();

% Some risky steady states for the purpose of solving the capital ratio x

% with some temproary variables

riskySteadyStates.Lambda=Parameters.beta*(1-Parameters.beta*Parameters.h-0.5*Parameters.beta*Parameters.h*Parameters.gamma*(1+Parameters.gamma)*var_z)/(1-Parameters.beta*Parameters.h);

riskySteadyStates.r=1/riskySteadyStates.Lambda;

riskySteadyStates.re=1/((1+cov_reLambda)*riskySteadyStates.Lambda);

riskySteadyStates.Q =1-riskySteadyStates.Lambda *cov_ILambda/(1+riskySteadyStates.Lambda)-2*riskySteadyStates.Lambda*var_I/(1+riskySteadyStates.Lambda);

m0=1/(1+0.5*Parameters.alpha*(Parameters.alpha-1)*var_shock1+0.5*Parameters.alpha*(Parameters.alpha-1)*var_L+Parameters.alpha*(1-Parameters.alpha)*cov_Lshock1);

m1=(1-Parameters.delta)*(0.5*Parameters.alpha*(Parameters.alpha-1)*var_shock1+0.5*Parameters.alpha*(Parameters.alpha-1)*var_L+Parameters.alpha*(1-Parameters.alpha)*cov_Lshock1-cov_qshock1)/(1+0.5*Parameters.alpha*(Parameters.alpha-1)*var_shock1+0.5*Parameters.alpha*(Parameters.alpha-1)*var_L+Parameters.alpha*(1-Parameters.alpha)*cov_Lshock1);

m2=(1-Parameters.delta)*(0.5*Parameters.alpha*(Parameters.alpha-1)*var_shock1+0.5*Parameters.alpha*(Parameters.alpha-1)*var_L+Parameters.alpha*(1-Parameters.alpha)*cov_Lshock1-cov_Qshock1)/(1+0.5*Parameters.alpha*(Parameters.alpha-1)*var_shock1+0.5*Parameters.alpha*(Parameters.alpha-1)*var_L+Parameters.alpha*(1-Parameters.alpha)*cov_Lshock1);

riskySteadyStates.re2=m1+m0*riskySteadyStates.re;

a0=(1+cov_OmegaLambda);

mue=-riskySteadyStates.Lambda*(riskySteadyStates.re-riskySteadyStates.r-(riskySteadyStates.re-riskySteadyStates.r)*cov_OmegaLambda+(cov_reLambda+cov_reOmega)*riskySteadyStates.re);

amu=riskySteadyStates.Lambda*(1+cov_OmegaLambda+cov_rkLambda+cov_rkOmega);

% Find the steady state value of capital ratio x by the following function

 function [Output_x2] = calculate_x_stochastic_Baseline(temp_x2) 
         
     denominat=(amu+Parameters.sigma*a0*m0-Parameters.sigma*riskySteadyStates.r*amu+(1-Parameters.sigma)*Parameters.xi*a0*m0)*(0.5*mue*(2-Parameters.kappa*temp_x2^2)/amu+a0*(Parameters.kappa*temp_x2+Parameters.epsilon)/amu)+(-a0+mue*temp_x2+Parameters.sigma*a0*m2+Parameters.sigma*a0*temp_x2*riskySteadyStates.r-Parameters.sigma*a0*riskySteadyStates.re2*temp_x2-Parameters.sigma*riskySteadyStates.r*mue*temp_x2+(1-Parameters.sigma)*Parameters.xi*a0*m2)*(Parameters.kappa*temp_x2+Parameters.epsilon);
     
     Output_x2=(Parameters.theta*(1-Parameters.sigma*a0)*(1+Parameters.epsilon*temp_x2+0.5*Parameters.kappa*temp_x2^2)*(Parameters.kappa*temp_x2+Parameters.epsilon)+(1-Parameters.sigma)*(0.5*Parameters.kappa*mue*temp_x2^2+Parameters.epsilon*mue*temp_x2+mue))*Parameters.theta*(1-Parameters.sigma*riskySteadyStates.r)*(1+Parameters.epsilon*temp_x2+0.5*Parameters.kappa*temp_x2^2)*denominat-(0.5*Parameters.kappa*mue*temp_x2^2+Parameters.epsilon*mue*temp_x2+mue)*(Parameters.theta*(1-Parameters.sigma*riskySteadyStates.r)*(1+Parameters.epsilon*temp_x2+0.5*Parameters.kappa*temp_x2^2))^2*(Parameters.epsilon+Parameters.kappa*temp_x2)-Parameters.theta*(1-Parameters.sigma)*(1+Parameters.epsilon*temp_x2+0.5*Parameters.kappa*temp_x2^2)*denominat^2;
     
 end

% Initial guess of solution

x0 = 0.05;

 temp_xvalue = fzero(@calculate_x_stochastic_Baseline,x0);

 count1 = 0;
 
while (count1 <20 && (temp_xvalue <0.09 || temp_xvalue> 0.5))
        
      count1 =count1 +1;
        
      x0 = 0.01 +x0;
      
   temp_xvalue = fzero(@calculate_x_stochastic_Baseline,x0);
   
end   

riskySteadyStates.x =  temp_xvalue;

% The other risky steady states

riskySteadyStates.rk=mue*(2-Parameters.kappa*riskySteadyStates.x^2)/(2*amu*(Parameters.kappa*riskySteadyStates.x+Parameters.epsilon))+a0/amu;

riskySteadyStates.rk2=m2+m0*riskySteadyStates.rk;

riskySteadyStates.K=(riskySteadyStates.Q/Parameters.alpha*(riskySteadyStates.rk2-1+Parameters.delta)*((1-Parameters.beta*Parameters.h-0.5*Parameters.beta*Parameters.h*Parameters.gamma*(1+Parameters.gamma)*var_z)*(1-Parameters.alpha)/Parameters.chi)^((Parameters.alpha-1)/(Parameters.varphi+Parameters.alpha)))^(1/(Parameters.alpha*(1-Parameters.alpha)/(Parameters.alpha+Parameters.varphi)+Parameters.alpha-1));

riskySteadyStates.L=((1-Parameters.alpha)*(1-Parameters.beta*Parameters.h-0.5*Parameters.beta*Parameters.h*Parameters.gamma*(1+Parameters.gamma)*var_z)/Parameters.chi*riskySteadyStates.K^Parameters.alpha)^(1/(Parameters.alpha+Parameters.varphi));

riskySteadyStates.Y=riskySteadyStates.K^Parameters.alpha*riskySteadyStates.L^(1-Parameters.alpha);

riskySteadyStates.I=Parameters.delta*riskySteadyStates.K;

riskySteadyStates.C=riskySteadyStates.K^Parameters.alpha*riskySteadyStates.L^(1-Parameters.alpha)-Parameters.delta*riskySteadyStates.K;

riskySteadyStates.Z=riskySteadyStates.C-Parameters.h*riskySteadyStates.C-Parameters.chi/(1+Parameters.varphi)*(riskySteadyStates.L)^(1+Parameters.varphi);

riskySteadyStates.Theta=Parameters.theta*(1+Parameters.epsilon*riskySteadyStates.x+0.5*Parameters.kappa*riskySteadyStates.x^2);

riskySteadyStates.q=Parameters.alpha*riskySteadyStates.L^(1-Parameters.alpha)*riskySteadyStates.K^(Parameters.alpha-1)/(riskySteadyStates.re2-1+Parameters.delta);

riskySteadyStates.Omega=Parameters.theta*(1-Parameters.sigma*riskySteadyStates.r)*(1+Parameters.epsilon*riskySteadyStates.x+Parameters.kappa/2*riskySteadyStates.x^2)/((amu+Parameters.sigma*a0-Parameters.sigma*riskySteadyStates.r*amu+(1-Parameters.sigma)*Parameters.xi*a0)*riskySteadyStates.rk+(mue+Parameters.sigma*a0*riskySteadyStates.r-Parameters.sigma*a0*riskySteadyStates.re-Parameters.sigma*riskySteadyStates.r*mue)*riskySteadyStates.x-a0);

riskySteadyStates.v=riskySteadyStates.Lambda*riskySteadyStates.Omega*riskySteadyStates.r+riskySteadyStates.r*cov_OmegaLambda*riskySteadyStates.Omega*riskySteadyStates.Lambda;

riskySteadyStates.mu_e=mue*riskySteadyStates.Omega;

riskySteadyStates.mu_s=(amu*riskySteadyStates.rk-a0)*riskySteadyStates.Omega;

riskySteadyStates.N=(Parameters.sigma*(riskySteadyStates.rk2-riskySteadyStates.r*(1-riskySteadyStates.x)-riskySteadyStates.re2*riskySteadyStates.x)+(1-Parameters.sigma)*Parameters.xi*riskySteadyStates.rk2)*riskySteadyStates.Q*riskySteadyStates.K/(1-Parameters.sigma*riskySteadyStates.r);

riskySteadyStates.Phi=riskySteadyStates.v/(riskySteadyStates.Theta-(riskySteadyStates.mu_s+riskySteadyStates.x*riskySteadyStates.mu_e));

riskySteadyStates.e = riskySteadyStates.x*riskySteadyStates.Q*riskySteadyStates.K/riskySteadyStates.q; 

riskySteadyStates.D = riskySteadyStates.Q*riskySteadyStates.K-riskySteadyStates.N-riskySteadyStates.q*riskySteadyStates.e;

riskySteadyStates.mus_xmue=riskySteadyStates.mu_s+riskySteadyStates.x*riskySteadyStates.mu_e;

riskySteadyStates.K

% Save the steady state values in a vector for dynare use

vRiskySteadyStates     =  zeros(26,1);

vRiskySteadyStates(1)  =  riskySteadyStates.Y;

vRiskySteadyStates(2)  =  riskySteadyStates.z;

vRiskySteadyStates(3)  =  riskySteadyStates.Lambda;

vRiskySteadyStates(4)  =  riskySteadyStates.x;

vRiskySteadyStates(5)  =  riskySteadyStates.re;

vRiskySteadyStates(6)  =  riskySteadyStates.r;

vRiskySteadyStates(7)  =  riskySteadyStates.Q;

vRiskySteadyStates(8)  =  riskySteadyStates.Theta;

vRiskySteadyStates(9)  =  riskySteadyStates.Phi;

vRiskySteadyStates(10)  =  riskySteadyStates.rk;

vRiskySteadyStates(11)  =  riskySteadyStates.v;

vRiskySteadyStates(12)  =  riskySteadyStates.Omega;

vRiskySteadyStates(13)  =  riskySteadyStates.mu_s;

vRiskySteadyStates(14)  =  riskySteadyStates.K;

vRiskySteadyStates(15)  =  riskySteadyStates.L;

vRiskySteadyStates(16)  =  riskySteadyStates.I;

vRiskySteadyStates(17)  =  riskySteadyStates.C;

vRiskySteadyStates(18)  =  riskySteadyStates.N;

vRiskySteadyStates(19)  =  riskySteadyStates.q;

vRiskySteadyStates(20)  =  riskySteadyStates.Z;

vRiskySteadyStates(21)  =  riskySteadyStates.mu_e;

vRiskySteadyStates(22)  =  riskySteadyStates.mus_xmue;

vRiskySteadyStates(23)  =  riskySteadyStates.e;

vRiskySteadyStates(24)  =  riskySteadyStates.D;

vRiskySteadyStates(25)  =  riskySteadyStates.re2;

vRiskySteadyStates(26)  =  riskySteadyStates.rk2;
   
% Save the covariance of C and L for computing welfare

baselineCovariance = struct('var_L',0,'var_CL',0,'var_C',0);

baselineCovariance.var_L=COV(15,15);

baselineCovariance.cov_CL=COV(15,18);

baselineCovariance.var_C=COV(18,18);

end