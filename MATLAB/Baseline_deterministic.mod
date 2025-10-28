//-------------------------------------------------------------------------

// This code is for Baseline GKQ model in the deterministic steady state.

// Call functions: (1)  "Baseline_deterministic_steadystate.m"

//                 (2)  "Solve_st_deterministic_Baseline.m"

// Called by:      (1)  "Baseline_GKQ.m"

//-------------------------------------------------------------------------

// Keqing Liu, Exeter

// Last update: June 2016

//-------------------------------------------------------------------------

// Clear everything and close windows.

close all

//-------------------------------------------------------------------------

// 1. Variables (22)

var Y z Lambda x re r Q Theta Phi rk v Omega mu_s K L I Iminus C N q Z zplus;  

// variables notations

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
// v      --    11) shadow cost of deposit from one unit of enet worth
// Omega  --    12) shadow price of net worth
// mu_s   --    13) credit spread return price
// K      --    14) capital
// L      --    15) labour
// I      --    16) investment
// Iminus --    17) lag term of I
// C      --    18) consumption
// N      --    19) bank's net worth
// q      --    20) price of bank equity
// Z      --    21) marginal utility of cunsumption
// zplus  --    22) one term ahead of z      

//-------------------------------------------------------------------------

// 2. Shock (1), financial shock (Psi)

varexo shock1; 

//-------------------------------------------------------------------------

// 3. Parameters 

parameters 

gamma beta alpha delta chi h varphi sigma xi theta epsilon kappa

// Parameters notations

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

//-------------------------------------------------------------------------

// 4. Steady State values, which is calculated in the code "Baseline_deterministic_steadystate.m".

mu_s_st mu_e_st Y_st K_st I_st L_st C_st N_st Phi_st x_st rk_st re_st r_st Q_st q_st Omega_st Theta_st Lambda_st Z_st v_st;

//-------------------------------------------------------------------------

// 5. Model (log-linearized version)

model(linear);

// Eq. (1)  Production function

Y=alpha*(-shock1)+alpha*K(-1)+(1-alpha)*L;

// Eq. (2) Resource constraint

Y_st*Y=C_st*C+I_st*I;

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

Z_st*Z=C_st*C-h*C_st*C(-1)-chi*(L_st)^(1+varphi)*L;

// Eq. (9) Labour supply function

(1-beta*h)*Y+beta*h*gamma*z(+1)=(1-beta*h)*(1+varphi)*L;

// Eq. (10) Stochastic discount factor

(1-beta*h)*Lambda_st*Lambda+gamma*beta*(Lambda_st*h-beta*h+1)*z-beta^2*h*gamma*zplus=0;

// Eq. (11) Definition of bank equity return R_e

q_st*re_st*re+re_st*q_st*q(-1)=(alpha^2*L_st^(1-alpha)*K_st^(alpha-1)+(1-delta)*q_st)*(-shock1)+alpha*(1-alpha)*K_st^(alpha-1)*L_st^(1-alpha)*L+alpha*(alpha-1)*L_st^(1-alpha)*K_st^(alpha-1)*K(-1)+(1-delta)*q_st*q;

// Eq. (12) Definition of firm equity return R_k

Q_st*rk_st*rk+rk_st*Q_st*Q(-1)=(alpha^2*L_st^(1-alpha)*K_st^(alpha-1)+(1-delta)*Q_st)*(-shock1)+alpha*(1-alpha)*K_st^(alpha-1)*L_st^(1-alpha)*L+alpha*(alpha-1)*L_st^(1-alpha)*K_st^(alpha-1)*K(-1)+(1-delta)*Q_st*Q;

// Eq. (13) Tobin's q

Q+(1/(1+Lambda_st))*Iminus=I-(1/(1+Lambda_st))*Lambda_st*I(+1);

// Eq. (14) Definition of lag term I

Iminus=I(-1);

// Eq. (15) Net worth accumulation

N_st*N=(sigma+(1-sigma)*xi)*Q_st*K_st*rk_st*rk-sigma*x_st*Q_st*K_st*re_st*re+sigma*(N_st+(x_st-1)*Q_st*K_st)*r_st*r+(sigma*(rk_st-x_st*re_st-(1-x_st)*r_st)+(1-sigma)*xi*rk_st)*Q_st*K_st*(Q(-1)+K(-1))+sigma*N_st*r_st*N(-1);

// Eq. (16) Moral hazard cost: the banker fraction of diversion

Theta_st*Theta=theta*(epsilon*x_st+kappa*x_st^2)*x;

// Eq. (17) Leverage ratio definition

N+Phi=Q+K;

// Eq. (18) Optimal leverage ratio

(Theta_st-mu_s_st)*Phi_st*Phi+Phi_st*Theta_st*Theta-Phi_st*mu_s_st*mu_s-mu_e_st*Phi_st*x_st*x=v_st*v;

// Eq. (19) Definition of nu

v_st*v=Lambda_st*Omega_st*r_st*(Lambda(+1)+Omega(+1)+r);

// Eq. (20) Definition of mu_s

mu_s_st*mu_s=Lambda_st*Omega_st*(rk_st-r_st)*Lambda(+1)+Lambda_st*Omega_st*(rk_st-r_st)*Omega(+1)+Lambda_st*Omega_st*rk_st*rk(+1)-Lambda_st*Omega_st*r_st*r;

// Eq. (21) Definition of Omega

Omega_st*Omega=sigma*mu_s_st*Phi_st*mu_s+sigma*mu_s_st*Phi_st*Phi+sigma*v_st*v;

// Eq. (22) Optimal capital ratio choice x

2*kappa*(mu_e_st*x_st+mu_s_st)*x_st*x+2*(kappa*x_st+epsilon)*mu_s_st*mu_s=0;

end;

//-------------------------------------------------------------------------
 
// 5. Shocks

shocks;

var shock1;

// Standard deviation of the shock (0.0069)

stderr 0.0069;

end;

resid(1);

steady;

check;

// IRF period: 0 for iteration, 40 for IRF results

stoch_simul(irf=0,order = 1);

conditional_variance_decomposition=1;








