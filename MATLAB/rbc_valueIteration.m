% this file solves the stochastic growth model in the slide using VALUE FUNCTION ITERATION

% kl, xmu

% clc
% clear all
% close all

%----------------------------------------------------------------
% 1. Calibration: Parameters and Steady Stataes
%----------------------------------------------------------------

P  = struct();                   % Parameters
SS = struct();                   % Steady states
G  = struct();                   % Grids

% Technology
P.aalpha = 0.3;                  % Capital Share
P.bbeta  = 0.991;                % Discount factor
P.ddelta = 0.0196;               % Depreciation

% Preference parameters
P.ggamma = 5;

% Productivity shocks
P.llambda = 0.95;                % Persistence parameter of the productivity shock
P.ssigma  = 0.007;               % S.D. of the productivity shock Z

% Compute Steady State values

SS.lss = 1/3;
SS.kss = ((1-P.bbeta*(1-P.ddelta))/(P.aalpha*P.bbeta))^(1/(P.aalpha-1))*SS.lss;
SS.css = (SS.kss^P.aalpha)*(SS.lss^(1-P.aalpha))-P.ddelta*SS.kss;
P.nnu  = SS.css/((1-P.aalpha)*SS.kss^P.aalpha*SS.lss^(-P.aalpha)*(1-SS.lss)+SS.css);
SS.vss = ((SS.css^P.nnu*(1-SS.lss)^(1-P.nnu))^(1-P.ggamma))/(1-P.ggamma);

%----------------------------------------------------------------
% 2. Declare size vectors for grids
%----------------------------------------------------------------

% Define boundaries for capital
% consider the state space of 50% to 150% capital
pRange_k_grid = 0.9;        
G.k_min = (1-pRange_k_grid)*SS.kss;
G.k_max = (1+pRange_k_grid)*SS.kss;
G.k_pts = 40;

G.k_grid  = linspace(G.k_min,G.k_max,G.k_pts);
G.k_dim = length(G.k_grid);

% Productivity
G.z_dim = 5;                     % number of nodes for technology process Z

%----------------------------------------------------------------
% 3. Tauchen 
%----------------------------------------------------------------

% find grid points and transition matrix using tauchen method
[G.Z,G.PI] = tauchen(G.z_dim,0,P.llambda,P.ssigma,3);

% size of state grids (the structure of solutions)
G.s_grid = ones(G.k_dim,G.z_dim);

% initialize guess solution for value function
v_guess = ones(size(G.s_grid)).*SS.vss;


% preparation for loop
v_old = v_guess;
v_update = zeros(size(G.s_grid));
l_update = ones(size(G.s_grid))*SS.lss;
c_update = ones(size(G.s_grid))*SS.css;
diff_v = v_update - v_old;

maxIteration = 1000;
v_history = zeros(length(G.k_grid),maxIteration);

tic

IterationStep = 0

%----------------------------------------------------------------
% 4. Iteration
%----------------------------------------------------------------


while (max(max(abs(diff_v)) > 0.1)) && (IterationStep < maxIteration)

    % take as given the initial (previous) value function as the value for the next period

    for j = 1:G.z_dim
        for i = 1:G.k_dim
            % z, k is the states of productivity and capital on the grid point
            % T_z is the transition probability for the next period productivity when the current TFP is z
            z      = G.Z(j);
            k      = G.k_grid(i);
            T_z    = G.PI(j,:);
            % this is find the maximum value given k,z, and future value
            v_update(i,j) = rbc_VI(P,G,z,k,T_z,v_old);
        end
    end

   v_history(:,IterationStep+1) = v_update(:,3);

    diff_v = v_update - v_old;

    % slow update!

%     updateRatio = 0.8;
%     v_old  = updateRatio .*v_update + (1  - updateRatio).*v_old;

    % quick update!
    v_old = v_update;

    IterationStep = IterationStep + 1

end

toc


% plot the solution

figure

hold on

for i = 1:G.z_dim
    
    plot(G.k_grid,v_update(:,i));
    
end 


% plot the iteration history

figure

hold on

for i = 1:10
    
    plot(G.k_grid,v_history(:,i));
    
end 





    
