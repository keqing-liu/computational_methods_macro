% real business cycle model using Chebychev polynomials and orthogonal collocation

%----------------------------------------------------------------
% 0. Housekeeping
%----------------------------------------------------------------

clc
clear all
close all

%----------------------------------------------------------------
% 1. Calibration
%----------------------------------------------------------------

P  = struct();                        % Parameters
SS = struct();                        % Steady states
G  = struct();                        % Grids

% Technology
P.aalpha = 0.3;                       % Capital Share
P.bbeta  = 0.991;                     % Discount factor
P.ddelta = 0.0196;                    % Depreciation

% Preference parameters
P.ggamma = 5;

% Productivity shocks
P.rrho = 0.95;                      % Persistence parameter of the productivity shock
P.ssigma  = 0.007;                  % S.D. of the productivity shock Z

%----------------------------------------------------------------
% 2. Declare size vectors
%----------------------------------------------------------------

% Productivity and capital
G.node_Z    = 5;                       % number of nodes for technology process Z
G.node_K    = 4;                       % number of polynomials for capital
% listSize  = length(nodeSizeList);      % steps in multinode iteration for capital

%----------------------------------------------------------------
% 3. Steady State + Tauchen 
%----------------------------------------------------------------

% Compute Steady State values

SS.lss = 1/3;
SS.kss = ((1-P.bbeta*(1-P.ddelta))/(P.aalpha*P.bbeta))^(1/(P.aalpha-1))*SS.lss;
SS.css = (SS.kss^P.aalpha)*(SS.lss^(1-P.aalpha))-P.ddelta*SS.kss;
P.nnu  = SS.css/((1-P.aalpha)*SS.kss^P.aalpha*SS.lss^(-P.aalpha)*(1-SS.lss)+SS.css);
SS.vss = ((SS.css^P.nnu*(1-SS.lss)^(1-P.nnu))^(1-P.ggamma))/(1-P.ggamma);

[G.Z,G.PI] = tauchen(G.node_Z,0,P.rrho,P.ssigma,3);

%----------------------------------------------------------------
% 4. Chebyshev Polynomials with orthogonal collocation
%----------------------------------------------------------------

% Define boundaries for capital
G.cover_grid = 0.25;
G.k_min = SS.kss*(1-G.cover_grid);
G.k_max = SS.kss*(1+G.cover_grid);

tic

G.eqs_num = G.node_Z*G.node_K;  % 一个等式对应的需要求解的theta的数量
    
% Find Zeros of the Chebyshev Polynomial of order 4, negative sign: 为了从小到大排列
G.zero_K = -cos((2*(1:G.node_K)'-1)*pi/(2*G.node_K));

% Define Chebyshev polynomials
G.Psi_k = ones(G.node_K,G.node_K);
G.Psi_k(:,2) = G.zero_K;

for i1 = 3:G.node_K
    G.Psi_k(:,i1) = 2*G.zero_K.*G.Psi_k(:,i1-1)-G.Psi_k(:,i1-2);
end

% Project collocation points in the K space
G.grid_k = ((G.zero_K+1)*(G.k_max-G.k_min))/2+G.k_min;

% Initial Guess for Chebyshev coefficients
ttheta_l_guess = zeros(G.eqs_num,1);
for z_index = 1:G.node_Z
    ttheta_l_guess((z_index-1)*G.node_K+1) = SS.lss;
end
    

% Solve for Chebyshev coefficients
ttheta_l = rbc_chebyshev_residuals(P,G,ttheta_l_guess);
        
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

