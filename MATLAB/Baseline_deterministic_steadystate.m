function [ys,params,check] = Baseline_deterministic_steadystate(ys,exo,M_,options_)
   
    NumberOfParameters = M_.param_nbr;
    for ii = 1:NumberOfParameters
      paramname = M_.param_names{ii};
      eval([ paramname ' = M_.params(' int2str(ii) ');']);
    end
    % initialize indicator
    check = 0;
    
    
    %% Enter model equations here
    
    options=optimset(); % set options for numerical solver
    
    Parameters = Parameters_settings();

SteadyStates = Solve_st_deterministic_Baseline(Parameters);

% 2. Initialize parameter values

gamma    =   Parameters.gamma;   

beta     =   Parameters.beta;  

alpha    =   Parameters.alpha;

delta    =   Parameters.delta; 

chi      =   Parameters.chi;  

h        =   Parameters.h;  

varphi   =   Parameters.varphi;   

sigma    =   Parameters.sigma;

xi       =   Parameters.xi;

theta    =   Parameters.theta; 

epsilon  =   Parameters.epsilon; 

kappa    =   Parameters.kappa; 

% 3. Initialize steady state values

Lambda_st  = SteadyStates.Lambda;

x_st       = SteadyStates.x;

re_st      = SteadyStates.re;

r_st       = SteadyStates.r;

Q_st       = SteadyStates.Q;

Theta_st   = SteadyStates.Theta;

Phi_st     = SteadyStates.Phi;

rk_st      = SteadyStates.rk;

v_st       = SteadyStates.v;

Omega_st   = SteadyStates.Omega;

mu_s_st    = SteadyStates.mu_s;

K_st       = SteadyStates.K;

L_st       = SteadyStates.L;

I_st       = SteadyStates.I;

Y_st       = SteadyStates.Y;

C_st       = SteadyStates.C;

N_st       = SteadyStates.N;

q_st       = SteadyStates.q;

Z_st       = SteadyStates.Z;

mu_e_st    = SteadyStates.mu_e;

% 4. Setting log-deviated variables equal to zero

mu_s =0;
Y=0;
K=0;
I=0;
L=0;
C=0;
N=0;
Phi=0;
x=0;
rk=0;
re=0;
r=0;
Q=0;
q=0;
Omega=0;
Theta=0;
Lambda=0;
Z=0;
z=0;
v=0;
Iminus=0;
zplus=0;

    %% end own model equations
    
    params=NaN(NumberOfParameters,1);
    for iter = 1:length(M_.params) %update parameters set in the file
      eval([ 'params(' num2str(iter) ') = ' M_.param_names{iter} ';' ])
    end
    
    NumberOfEndogenousVariables = M_.orig_endo_nbr; %auxiliary variables are set automatically
    for ii = 1:NumberOfEndogenousVariables
      varname = M_.endo_names{ii};
      eval(['ys(' int2str(ii) ') = ' varname ';']);

end
    