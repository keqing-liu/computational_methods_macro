//-------------------------------------------------------------------------

// This code is for Baseline GKQ model in the stochastic steady state.

// Condition:      (1)  After running "Solve_st_stochastic_Baseline.m"

//                 (2)  run with "noclearall"

// Called by:      (1)  "Baseline_GKQ.m"

//-------------------------------------------------------------------------

// Keqing Liu, Exeter

// Last update: May 2016

//-------------------------------------------------------------------------

// Clear everything and close windows.

close all

//-------------------------------------------------------------------------

// 1. Variables (26)

var Y z Lambda x re r Q Theta Phi rk v Omega mu_s K L I Iminus C N q Z mu_e zplus mus_xmue e D;

// Y      --    1)  output
// z      --    2)  ratio of Z, where Z is marginal utility of cunsumption
// Lambda --    3)  stochastic discount factor
// x      --    4)  bank capital ratio
// re     --    5)  return of bank equity
// r      --    6)  return of bank deposit
// Q      --    7)  price of capital/bank asset
// Theta  --    8)  banker's fraction of diversion if he cheat
// Phi    --    9)  leverage(bank assets/ bank equity ratio)
// rk     --    10) return of bank's borrowing to firms
// v      --    11) shadow cost of the deposit
// Omega  --    12) shadow price of net worth
// mu_s   --    13) bank asset return in excess of bank deposit
// K      --    14) capital
// L      --    15) labour
// I      --    16) investment
// Iminus --    17) lag term of I
// C      --    18) consumption
// N      --    19) bank's net worth
// q      --    20) price of bank equity
// Z      --    21) marginal utility of cunsumption
// zplus  --    22) one term ahead of z   
// mu_e   --    23) extra cost of issuing deposits
// mus_xmue --  24) net profit with bank balance sheet x
// e      --    25) amount of bank equities
// D      --    26) amount of deposits

//-------------------------------------------------------------------------

// 2. Shock (1), financial shock (Psi)

varexo shock1;

// 3. Parameters

parameters 

// Parameters notations

gamma beta alpha delta chi h varphi sigma xi theta epsilon kappa

//   gamma   --  risk aversion
//   beta    --  time discount factor
//   alpha   --  production function share of capital
//   delta   --  phyisical depreciation rate 
//   chi     --  disutility parameter of labour supply
//   h       --  habit parameter in utility function
//   varphi  --  labour elasticity
//   sigma   --  bank survival rate
//   xi      --  fraction of capital for new banker start-up
//   theta, epsilon, kappa -- banker fraction of diversion parameters 

//   The risky steady states from "vRiskySteadyStates.mat"

mu_e_st1 mu_s_st1 Y_st1 K_st1 I_st1 L_st1 C_st1 N_st1 Phi_st1 x_st1 rk_st1 re_st1 r_st1 Q_st1 q_st1 Omega_st1 Theta_st1 Lambda_st1 Z_st1 v_st1 re2_st1 rk2_st1 mus_xmue_st1 e_st1 D_st1;

gamma   =  2;    
  
beta    =  0.99;   

alpha   =  0.33;   

delta   =  0.025;   

chi     =  0.25;    

h       =  0.75;    

varphi  =  1/3;    

sigma   =  0.9685;  

xi      =  0.0289;  

theta   =  0.264;   

epsilon =  -1.21;   

kappa   =  13.41;  

Y_st1   =  vRiskySteadyStates_Baseline(1);

z_st1   =  vRiskySteadyStates_Baseline(2);

Lambda_st1 =  vRiskySteadyStates_Baseline(3);

x_st1   =  vRiskySteadyStates_Baseline(4);

re_st1  =  vRiskySteadyStates_Baseline(5);

r_st1   =  vRiskySteadyStates_Baseline(6);

Q_st1     = vRiskySteadyStates_Baseline(7);

Theta_st1 =  vRiskySteadyStates_Baseline(8);

Phi_st1 =  vRiskySteadyStates_Baseline(9);

rk_st1  =  vRiskySteadyStates_Baseline(10);

v_st1   =  vRiskySteadyStates_Baseline(11);

Omega_st1 = vRiskySteadyStates_Baseline(12);

mu_s_st1  = vRiskySteadyStates_Baseline(13);

K_st1     = vRiskySteadyStates_Baseline(14);

L_st1     = vRiskySteadyStates_Baseline(15);

I_st1     = vRiskySteadyStates_Baseline(16);

C_st1     = vRiskySteadyStates_Baseline(17);

N_st1     = vRiskySteadyStates_Baseline(18);

q_st1     = vRiskySteadyStates_Baseline(19);

Z_st1     = vRiskySteadyStates_Baseline(20);

mu_e_st1  = vRiskySteadyStates_Baseline(21);

mus_xmue_st1= vRiskySteadyStates_Baseline(22);

e_st1     = vRiskySteadyStates_Baseline(23);

D_st1     = vRiskySteadyStates_Baseline(24);

re2_st1   = vRiskySteadyStates_Baseline(25);

rk2_st1   = vRiskySteadyStates_Baseline(26);

//-------------------------------------------------------------------------

// 5. Model (log-linearized version)

model(linear);

// Eq. (1)  Production function

Y=alpha*(-shock1)+alpha*K(-1)+(1-alpha)*L;

// Eq. (2) Resource constraint

Y_st1*Y=C_st1*C+I_st1*I;

// Eq. (3) Capital accumulation function

K=(1-delta)*(-shock1)+(1-delta)*K(-1)+delta*I;

// Eq. (4) Euler equation 

r+Lambda(+1)=0;

// Eq. (5) Euler equation with bank outside equity return

Lambda(+1)+re(+1)=0;

// Eq. (6) Definition of z 

z+Z(-1)=Z;

// Eq. (7) Definition of one period ahead z (Question: Should it be predetermined?)

zplus=z(+1);

// Eq. (8) Definition of Z

Z_st1*Z=C_st1*C-h*C_st1*C(-1)-chi*(L_st1)^(1+varphi)*L;

// Eq. (9) Labour supply function

(1-alpha)*(1-beta*h)*Y_st1*Y+beta*h*gamma*(1-alpha)*Y_st1*z(+1)=chi*(1+varphi)*L_st1^(1+varphi)*L;

// Eq. (10) Stochastic discount factor

(1-beta*h)*Lambda_st1*Lambda+beta*gamma*(Lambda_st1*h-beta*h+1)*z-beta^2*h*gamma*zplus=0; // (expectations?)

// Eq. (11) Definition of bank equity return R_e

q_st1*re2_st1*re+re2_st1*q_st1*q(-1)=(alpha^2*L_st1^(1-alpha)*K_st1^(alpha-1)+(1-delta)*q_st1)*(-shock1)+alpha*(1-alpha)*K_st1^(alpha-1)*L_st1^(1-alpha)*L+alpha*(alpha-1)*L_st1^(1-alpha)*K_st1^(alpha-1)*K(-1)+(1-delta)*q_st1*q;

// Eq. (12) Definition of firm equity return R_k

Q_st1*rk2_st1*rk+rk2_st1*Q_st1*Q(-1)=(alpha^2*L_st1^(1-alpha)*K_st1^(alpha-1)+(1-delta)*Q_st1)*(-shock1)+alpha*(1-alpha)*K_st1^(alpha-1)*L_st1^(1-alpha)*L+alpha*(alpha-1)*L_st1^(1-alpha)*K_st1^(alpha-1)*K(-1)+(1-delta)*Q_st1*Q;

// Eq. (13) Tobin's q

Q+(1/(1+Lambda_st1))*Iminus=I-(1/(1+Lambda_st1))*Lambda_st1*I(+1);

// Eq. (14) Definition of lag term I

Iminus=I(-1);

// Eq. (15) Net worth accumulation

N_st1*N=(sigma+(1-sigma)*xi)*Q_st1*K_st1*rk2_st1*rk-sigma*x_st1*Q_st1*K_st1*re2_st1*re+sigma*(N_st1+(x_st1-1)*Q_st1*K_st1)*r_st1*r+(sigma*(rk2_st1-x_st1*re2_st1-(1-x_st1)*r_st1)+(1-sigma)*xi*rk2_st1)*Q_st1*K_st1*(Q(-1)+K(-1))+sigma*N_st1*r_st1*N(-1)+sigma*Q_st1*K_st1*(r_st1-re2_st1)*x(-1);

// Difference: sigma*Q_st1*K_st1*(r_st1-re2_st1)*x(-1);

// Eq. (16) Moral hazard cost: the banker fraction of diversion

Theta_st1*Theta=theta*(epsilon*x_st1+kappa*x_st1^2)*x;

// Eq. (17) Leverage ratio definition

N+Phi=Q+K;

// Eq. (18) Optimal leverage ratio

(Theta_st1-mu_s_st1-x_st1*mu_e_st1)*Phi_st1*Phi+Phi_st1*Theta_st1*Theta-Phi_st1*mu_s_st1*mu_s-Phi_st1*x_st1*mu_e_st1*x-Phi_st1*x_st1*mu_e_st1*mu_e-v_st1*v=0;

// Eq. (19) Definition of v

v_st1*v=Lambda_st1*Omega_st1*r_st1*Lambda(+1)+Lambda_st1*Omega_st1*r_st1*Omega(+1)+Lambda_st1*Omega_st1*r_st1*r;

// Eq. (20) Definition of mu_s

mu_s_st1*mu_s=Lambda_st1*Omega_st1*(rk_st1-r_st1)*Lambda(+1)+Lambda_st1*Omega_st1*(rk_st1-r_st1)*Lambda_st1*Omega(+1)+rk_st1*Lambda_st1*Omega_st1*rk(+1)-r_st1*Lambda_st1*Omega_st1*r;

// Eq. (21) Definition of mu_e

mu_e_st1*mu_e-Lambda_st1*Omega_st1*(r_st1-re_st1)*Lambda(+1)-Lambda_st1*Omega_st1*(r_st1-re_st1)*Omega(+1)+Lambda_st1*Omega_st1*re_st1*re(+1)-Lambda_st1*Omega_st1*r_st1*r=0;

// Eq. (22) Definition of Omega

Omega_st1*Omega=sigma*(mu_s_st1+x_st1*mu_e_st1)*Phi_st1*Phi+sigma*mu_s_st1*Phi_st1*mu_s+sigma*x_st1*mu_e_st1*Phi_st1*x+sigma*x_st1*mu_e_st1*Phi_st1*mu_e+sigma*v_st1*v;

// Eq. (23) Optimal capital ratio choice x

2*kappa*(mu_e_st1*x_st1+mu_s_st1)*x_st1*x+2*(kappa*x_st1+epsilon)*mu_s_st1*mu_s+(kappa*x_st1^2-2)*mu_e_st1*mu_e=0;

// Eq. (24) Definition of mus_xmue

mus_xmue_st1*mus_xmue=mu_s_st1*mu_s+x_st1*mu_e_st1*(x+mu_e);

// Eq. (25) Definition of x

e + q = x + Q + K;

// Eq. (26) deposit D

D_st1*D + N_st1*N+q_st1*e_st1*(q+e)=Q_st1*K_st1*(Q+K);

end;

//-------------------------------------------------------------------------
 
// 6. Shocks

shocks;

var shock1;

// Standard deviation of the shock (0.0069)

stderr 0.0069;

end;

resid(1);

steady;

check;

 stoch_simul(irf=0,order = 1);

conditional_variance_decomposition=1;
