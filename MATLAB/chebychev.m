% Stochastic neoclassical growth model using Chebychev polynomials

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
P.ssigma  = 0.007;                % S.D. of the productivity shock Z

%----------------------------------------------------------------
% 2. Declare size vectors
%----------------------------------------------------------------

% Productivity and capital
G.shock_num = 5;                       % number of nodes for technology process Z
nodeSizeList = 4;                     % number of polynomials for capital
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

[G.Z,G.PI] = tauchen(G.shock_num,0,P.rrho,P.ssigma,3);

%----------------------------------------------------------------
% 4. Spectral Method using Chebychev Polynomials
%----------------------------------------------------------------

% Define boundaries for capital
G.cover_grid = 0.25;
G.k_min = SS.kss*(1-G.cover_grid);
G.k_max = SS.kss*(1+G.cover_grid);

tic

% for multinode_step = 1:listSize
    
    G.node_num = nodeSizeList;
    G.M = G.node_num*G.shock_num;  % 一个等式对应的需要求解的theta的数量
    
    % Find Zeros of the Chebychev Polynomial on order 4, negative sign: 为了从小到大排列
    G.ZC = -cos((2*(1:G.node_num)'-1)*pi/(2*G.node_num));

    % Define Chebychev polynomials
    G.T_k = ones(G.node_num,G.node_num);
    G.T_k(:,2) = G.ZC;

    for i1 = 3:G.node_num
        G.T_k(:,i1) = 2*G.ZC.*G.T_k(:,i1-1)-G.T_k(:,i1-2);
    end

        % Project collocation points in the K space
        G.grid_k = ((G.ZC+1)*(G.k_max-G.k_min))/2+G.k_min;

        % Initial Guess for Chebyshev coefficients
          ttheta_guess = zeros(2*G.M,1);
            for z_index = 1:G.shock_num
                ttheta_guess((z_index-1)*G.node_num+1)   = SS.vss;
                ttheta_guess((z_index-1)*G.node_num+G.M+1) = SS.lss;
            end
    
% 1 - 20 个theta是V前面的系数，21-40是l前面的系数，每四个一组，第一个是稳态对应的theta


        % Solve for Chebyshev coefficients
        ttheta = residual_fcn(P,G,ttheta_guess);
        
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

% Euler Equation Error on the Grid
