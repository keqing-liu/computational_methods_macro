% this file solves the stochastic growth model in the slide using VALUE FUNCTION ITERATION

% kl, xmu

% main file

% rbc_VI.m
% tauchen.m
% allterp11.m

clc
clear
close all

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

% Compute Steady State values, not necessary
SS.lss = 1/3;
SS.kss = ((1-P.bbeta*(1-P.ddelta))/(P.aalpha*P.bbeta))^(1/(P.aalpha-1))*SS.lss;
SS.css = (SS.kss^P.aalpha)*(SS.lss^(1-P.aalpha))-P.ddelta*SS.kss;
P.nnu  = SS.css/((1-P.aalpha)*SS.kss^P.aalpha*SS.lss^(-P.aalpha)*(1-SS.lss)+SS.css);
SS.vss = ((SS.css^P.nnu*(1-SS.lss)^(1-P.nnu))^(1-P.ggamma))/(1-P.ggamma);

%----------------------------------------------------------------
% 2. Declare size vectors for grids
%----------------------------------------------------------------

% Define boundaries for capital
% consider the state space of 10% to 190% capital
pRange_k_grid = 0.1;        
G.k_min = (1-pRange_k_grid)*SS.kss;
G.k_max = (1+pRange_k_grid)*SS.kss;
G.k_pts = 21;

G.k_grid  = linspace(G.k_min,G.k_max,G.k_pts);
G.k_dim   = G.k_pts; % unnecessarty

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
k_update = ones(size(G.s_grid))*SS.kss;

maxIteration = 500;
% v_history = zeros(length(G.k_grid),maxIteration);

tic

IterationStep = 0

v_reshaped_old =  reshape(v_old, size(G.s_grid,1)*size(G.s_grid,2),1);
v_reshaped_update =  reshape(v_update, size(G.s_grid,1)*size(G.s_grid,2),1);
l_reshaped_update =  reshape(l_update, size(G.s_grid,1)*size(G.s_grid,2),1);
c_reshaped_update =  reshape(c_update, size(G.s_grid,1)*size(G.s_grid,2),1);

diff_v = v_reshaped_update - v_reshaped_old;


%----------------------------------------------------------------
% 4. Iteration
%----------------------------------------------------------------

while (max(abs(diff_v)) > 0.1) && (IterationStep < maxIteration)

    % take as given the initial (previous) value function as the value for the next period

    parfor j = 1:length(v_reshaped_old)
            % z, k is the states of productivity and capital on the grid point
        % T_z is the transition probability for the next period productivity when the current TFP is z
        [k_ind, z_ind] = ind2sub(size(G.s_grid),j);
        k = G.k_grid(k_ind);
        z   = G.Z(z_ind);
        T_z = G.PI(z_ind,:);    
        % this is find the maximum value given k,z, and future value
        [v_reshaped_update(j) c_reshaped_update(j) l_reshaped_update(j)] = rbc_VI2(P,G,z,k,T_z,v_reshaped_old);

    end    
    
    diff_v = v_reshaped_update - v_reshaped_old;

    % slow update!

    updateRatio = 1;
    v_reshaped_old  = updateRatio.*v_reshaped_update + (1  - updateRatio).*v_reshaped_old;

    % quick update!
%    v_old = v_update;

    IterationStep = IterationStep + 1

end

toc

c_update = reshape(c_reshaped_update, size(G.s_grid,1),size(G.s_grid,2));
l_update = reshape(l_reshaped_update, size(G.s_grid,1),size(G.s_grid,2));
v_update = reshape(v_reshaped_update, size(G.s_grid,1),size(G.s_grid,2));

% plot the solution of consumption and value

figure
hold on

for i = 1:G.z_dim 
    plot(G.k_grid,c_update(:,i));
end 

figure
hold on

for i = 1:G.z_dim
    plot(G.k_grid,v_update(:,i));
end 
