%-------------------------------------------------------------------------

% This code is for the benchmark GK model: both TFP and financial shocks are considered (non-linear original system of equations)

% (1) utility function with habit formation and CRRA labor disutility, separable

% (2) labor disutility is L_t^(1 + vvarphi)/(1 + vvarphi) 

% (3) monetary policy in terms of Taylor rule of nominal interest rate, responding to inflation and output gap

% (4) with investment adjustment cost. elasticity of investment to asset price: 1.

%-------------------------------------------------------------------------

% KL

%-------------------------------------------------------------------------

% Clear everything and close windows.

close all

%-------------------------------------------------------------------------

% 1. Variables (24)

var

Y K I C L mc Llambda Uc pphi N q Oomega mmus nnu r rk vvarrho z w infl R G A crisis;

% variables notations

% (1)  Y        ------  output
% (2)  K        ------  capital
% (3)  I        ------  investment
% (4)  C        ------  consumption
% (5)  L        ------  labor

% (6)  mc       ------  marginal cost (inverse of mark-up)
% (7)  Llambda  ------  stochastic discount factor
% (8)  Uc       ------  marginal utility of consumption
% (9)  pphi     ------  bank leverage ratio, bank asset / bank capital
% (10) N        ------  bank net worth, bank equity
% (11) q        ------  real asset price, capital price

% (12) Oomega   ------  shadow prices of net worth
% (13) mmus     ------  shadow price ....
% (14) nnu      ------  shadow price ....
% (15) r        ------  real rate of deposits
% (16) rk       ------  real return of investment project (firm equity)

% (17) z        ------  rental return on capital
% (18) w        ------  real wage

% (19) infl     ------  inflation rate
% (20) R        ------  nominal interest rate
% (21) vvarrho  ------  growth rate of bank net worth

% exogenous shocks

% (22) G        ------  government purchase
% (23) A        ------  TFP
% (24) crisis   ------  financial (capital quality) shock

%-------------------------------------------------------------------------

% 2. Shock (2), TFP shock (e_A), financial shock (e_crisis)

varexo e_A e_crisis; 

%-------------------------------------------------------------------------

% 3. Parameters 

parameters 

vvarphi bbeta cchi ddelta aalpha eepsilon ttheta h oomega ssigma Ttheta b_r b_infl b_Y rrho_A rrho_crisis stderr_e_A stderr_e_crisis

%-------------------------------------------------------------------------

  % Parameters explanations, see 'GK_parameterSS.m'

%-------------------------------------------------------------------------

% 4. Steady State values

Y_ss K_ss I_ss C_ss L_ss mc_ss Llambda_ss pphi_ss N_ss q_ss Oomega_ss mmus_ss nnu_ss r_ss rk_ss z_ss w_ss G_ss Uc_ss vvarrho_ss;

% incorporate parameters and steady stataes

vvarphi    =  temp_vvarphi;   

bbeta     =   temp_bbeta; 

cchi      =   temp_cchi;

ddelta    =   temp_ddelta; 

aalpha    =   temp_aalpha;

eepsilon  =   temp_eepsilon; 

ttheta    =   temp_ttheta;

h         =   temp_h;

oomega    =   temp_oomega;

ssigma    =   temp_ssigma;

Ttheta    =   temp_Ttheta;

b_r       =   temp_b_r;

b_infl    =   temp_b_infl;

b_Y       =   temp_b_Y;

rrho_A       =   temp_rrho_A ;

rrho_crisis      =   temp_rrho_crisis;

stderr_e_A = temp_stderr_e_A;

stderr_e_crisis = temp_stderr_e_crisis;

% steady state values

Y_ss        = temp_Y_ss;

K_ss        = temp_K_ss;

I_ss        = temp_I_ss;

C_ss        = temp_C_ss;

L_ss        = temp_L_ss;

mc_ss       = temp_mc_ss;  
  
Llambda_ss  = temp_Llambda_ss;

pphi_ss     = temp_pphi_ss;

N_ss        = temp_N_ss;

q_ss        = temp_q_ss;

Oomega_ss   = temp_Oomega_ss;

mmus_ss      = temp_mmus_ss;

nnu_ss      = temp_nnu_ss;

r_ss       = temp_r_ss;

rk_ss      = temp_rk_ss;

w_ss      =  temp_w_ss;

z_ss       =  temp_z_ss;

G_ss       =  temp_G_ss;

Uc_ss       =  temp_Uc_ss;

vvarrho_ss       =  temp_vvarrho_ss;

%-------------------------------------------------------------------------

% 5. Model (original version)

model;

% Eq. (1)  Production function  

Y_ss * exp(Y) = exp(A) * (exp(-crisis) * K_ss* exp(K(-1)))^aalpha * (L_ss * exp(L))^(1 - aalpha);

% Eq. (2) Resource constraint 

Y_ss * exp(Y) = C_ss * exp(C) + I_ss * exp(I) + G_ss * exp(G);

% Eq. (3) capital accumulation function 

K_ss * exp(K) = I_ss * exp(I) + (1 - ddelta)* (exp(-crisis) * K_ss * exp(K(-1)));

% Eq. (4) Asset prices  (linearized equation)

q + (1/(1 + Llambda_ss)) * I(-1) = I - (1/(1 + Llambda_ss))*Llambda_ss*I(+1);

% Eq. (5) definition of expost return of bank asset 

rk_ss * exp(rk) = exp(-crisis) * (z_ss* exp(z) + (1 - ddelta)*exp(q))/exp(q(-1));

% Eq. (6) Definition of rental rate of capital z

z_ss * exp(z) =  aalpha * exp(A) *mc_ss* exp(mc) * (L_ss* exp(L) / exp(-crisis)/ K_ss/exp(K(-1)))^(1 - aalpha);

% Eq. (7) Euler equation  

Llambda_ss * exp(Llambda(+1)) * r_ss * exp(R)/exp(infl(+1)) = 1;

% Eq. (8) Definition of stochastic discount factor

Llambda_ss * exp(Llambda) = bbeta * exp(Uc) / exp(Uc(-1));

% Eq. (9) Definition of marginal utility of consumption 

Uc_ss * exp(Uc) = 1/(C_ss * exp(C) - h * C_ss * exp(C(-1))) - bbeta * h / (C_ss * exp(C(+1)) - h * C_ss * exp(C)); 

% Eq. (10) Definition of real wage rate

w_ss * exp(w) = (1 - aalpha) * mc_ss * exp(mc) * exp(A) * (exp(-crisis) * K_ss * exp(K(-1))/(L_ss * exp(L)))^aalpha;

% Eq. (11) Labour market equilibrium

w_ss * exp(w) * Uc_ss * exp(Uc)  = cchi * (L_ss * exp(L))^vvarphi;

% Eq. (12) Definition of leverage ratio 

exp(pphi) * exp(N) = exp(q) * exp(K);

% Eq. (13) Optimal leverage ratio 

pphi_ss * exp(pphi) = nnu_ss * exp(nnu)/(Ttheta - mmus_ss * exp(mmus));

% Eq. (14)  Definition of mmus

mmus_ss * exp(mmus) =Llambda_ss * exp(Llambda(+1)) * Oomega_ss * exp(Oomega(+1)) * (rk_ss * exp(rk(+1)) - r_ss*exp(r));

% Eq. (15) Definition of nnu  

nnu_ss * exp(nnu) =  Llambda_ss * exp(Llambda(+1)) * Oomega_ss * exp(Oomega(+1)) * r_ss* exp(r);

% Eq. (16) Definition of Oomega

Oomega_ss*exp(Oomega) = 1 - ssigma + ssigma * (pphi_ss * exp(pphi)*mmus_ss * exp(mmus)  + nnu_ss * exp(nnu));

% Eq. (17) net worth accumulation

N_ss * exp(N) = ssigma * vvarrho_ss * exp(vvarrho) * N_ss* exp(N(-1)) + oomega * exp(q(-1)) * K_ss * exp(K(-1));

% Eq. (18) definition of vvarrho

vvarrho_ss*exp(vvarrho) =  (rk_ss * exp(rk) - r_ss * exp(r(-1))) * pphi_ss * exp(pphi(-1)) + r_ss * exp(r(-1));

% Eq. (19) NKPC (linearized version)

infl = bbeta*infl(+1) + (1 - aalpha)/(1 - aalpha + aalpha*eepsilon) * (1 - ttheta)*(1 - bbeta* ttheta)/ttheta * mc;

% Eq. (20) Taylor rule  

R = (1 - b_r)*(b_infl*infl + b_Y*mc) + b_r* R(-1);

% Eq. (21) Fisher equation

exp(r) = exp(R)/exp(infl(+1));

% Eq. (22) AR(1) process Technology

A = rrho_A * A(-1) + e_A; 

% Eq. (23) AR(1) process Financial shock

crisis = rrho_crisis * crisis(-1) + e_crisis;

% Eq. (24) government expenditure

G = 0;

end;

%-------------------------------------------------------------------------
 
% 5. Shocks

shocks;

var e_A;

stderr stderr_e_A;

var e_crisis;

stderr stderr_e_crisis;

end;

resid(1);

steady;

check;

% do not report error when BK condition is not satisfied

options_.noprint= 1;

% IRF period: 30 for IRF results

stoch_simul(irf=30,order = 1,nograph) Y K I C pphi N q Oomega nnu;

conditional_variance_decomposition = 1;








