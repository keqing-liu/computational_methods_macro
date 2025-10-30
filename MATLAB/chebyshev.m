% solve the same RBC model using Chebyshev polynomials and orthogonal collocation

%----------------------------------------------------------------
% 0. Housekeeping
%----------------------------------------------------------------

clc
clear all
close all

%----------------------------------------------------------------
% 1. Calibration
%----------------------------------------------------------------

P      = struct();                        % Parameters
SS     = struct();                        % Steady states
Cheby  = struct();                        % Elements related to Chebyshev polynomials

% Technology
P.aalpha = 0.3;                       % Capital Share
P.bbeta  = 0.991;                     % Discount factor
P.ddelta = 0.0196;                    % Depreciation

% Preference parameters
P.ggamma = 5;

% Productivity shocks
P.rrho = 0.95;                      % Persistence parameter of the productivity shock
P.ssigma  = 0.007;                % S.D. of the productivity shock Z

%----------------------------------------------------------------
% 2. Declare size vectors
%----------------------------------------------------------------

% Productivity and capital
Cheby.node_Z = 5;                        % number of nodes for technology process Z
Cheby.node_K = 4;                        % number of polynomials for capital
% listSize  = length(Cheby.node_K);      % steps in multinode iteration for capital

%----------------------------------------------------------------
% 3. Steady State + Tauchen 
%----------------------------------------------------------------

% Compute Steady State values

SS.lss = 1/3;
SS.kss = ((1-P.bbeta*(1-P.ddelta))/(P.aalpha*P.bbeta))^(1/(P.aalpha-1))*SS.lss;
SS.css = (SS.kss^P.aalpha)*(SS.lss^(1-P.aalpha))-P.ddelta*SS.kss;
P.nnu  = SS.css/((1-P.aalpha)*SS.kss^P.aalpha*SS.lss^(-P.aalpha)*(1-SS.lss)+SS.css);
SS.vss = ((SS.css^P.nnu*(1-SS.lss)^(1-P.nnu))^(1-P.ggamma))/(1-P.ggamma);

[Cheby.Z,Cheby.PI] = tauchen(Cheby.node_Z,0,P.rrho,P.ssigma,3);

%----------------------------------------------------------------
% 4. Spectral Method using Chebychev Polynomials
%----------------------------------------------------------------

% Define boundaries for capital
Cheby.cover_grid = 0.25;
Cheby.k_min = SS.kss*(1-Cheby.cover_grid);
Cheby.k_max = SS.kss*(1+Cheby.cover_grid);

tic

% for multinode_step = 1:listSize

Cheby.eqs_num_V = Cheby.node_K*Cheby.node_Z;  % 一个等式对应的需要求解的theta的数量
    
% Find Zeros of the Chebychev Polynomial on order 4, negative sign: 为了从小到大排列
Cheby.collocation = -cos((2*(1:Cheby.node_K)'-1)*pi/(2*Cheby.node_K));

% Define Chebychev polynomials
Cheby.Psi_k = ones(Cheby.node_K,Cheby.node_K);
Cheby.Psi_k(:,2) = Cheby.collocation;

for i1 = 3:Cheby.node_K
    Cheby.Psi_k(:,i1) = 2*Cheby.collocation.*Cheby.Psi_k(:,i1-1)-Cheby.Psi_k(:,i1-2);
end

% Project collocation points in the K space
Cheby.collocation_k = ((Cheby.collocation+1)*(Cheby.k_max-Cheby.k_min))/2+Cheby.k_min;

% Initial Guess for Chebyshev coefficients
ttheta_guess = zeros(2*Cheby.eqs_num_V,1);
for z_index = 1:Cheby.node_Z
    ttheta_guess((z_index-1)*Cheby.node_K+1)                 = SS.vss;
    ttheta_guess((z_index-1)*Cheby.node_K+Cheby.eqs_num_V+1) = SS.lss;
end
    
% 1 - 20 个theta是V前面的系数，21-40是l前面的系数，每四个一组，第一个是稳态对应的theta

% Solve for Chebyshev coefficients
ttheta = residual_fcn(P,Cheby,ttheta_guess);
        
% end

toc

% assignment 2

%----------------------------------------------------------------
% 3. Compute Decision rules +  Euler Errors
%----------------------------------------------------------------

%----------------------------------------------------------------
% 4. Figures: plot the results
%----------------------------------------------------------------

% Decision Rules

