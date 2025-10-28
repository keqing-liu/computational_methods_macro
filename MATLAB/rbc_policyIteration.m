% this file solves the time iteration method to solve the stochastic growth model

% kl, xmu

clc
clear all
close all

%----------------------------------------------------------------
% 1. Calibration: Parameters and Steady Stataes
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
P.rrho    = 0.95;                     % Persistence parameter of the productivity shock
P.ssigma  = 0.007;                    % S.D. of the productivity shock Z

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
% consider the state space of 90% to 190% capital
pRange_k_grid = 0.9;
G.k_min = (1-pRange_k_grid)*SS.kss;
G.k_max = (1+pRange_k_grid)*SS.kss;
G.k_pts = 101;

G.k_grid  = linspace(G.k_min,G.k_max,G.k_pts);
G.k_pts = length(G.k_grid);

% Productivity
G.z_dim = 21;                 % number of nodes for technology process Z

%----------------------------------------------------------------
% 3. Tauchen 
%----------------------------------------------------------------

% find grid points and transition matrix using tauchen method
[G.Z,G.PI] = tauchen(G.z_dim,0,P.rrho,P.ssigma,3);

% size of state grids (the structure of solutions)
G.s_grid = ones(G.k_pts,G.z_dim);

% initialize guess solution for labor
l_guess = ones(size(G.s_grid)).*SS.lss;
c_guess = zeros(size(G.s_grid));

% preparation for loop
l_old = l_guess;
l_update = zeros(size(G.s_grid));
c_update = zeros(size(G.s_grid));

IterationStep = 0;

l_reshaped_old =  reshape(l_old, size(G.s_grid,1)*size(G.s_grid,2),1);
l_reshaped_update =  reshape(l_update, size(G.s_grid,1)*size(G.s_grid,2),1);

diff_l = l_reshaped_update - l_reshaped_old;

tic

while (max(abs(diff_l) > 0.0001)) && (IterationStep < 1000)

    % in this loop, we calculate the current decision of labor for every nodes of the capital and tech (k,z)
    % take the guess (previous) solution as given as policy functions to calculate expecations

    parfor j = 1:length(l_reshaped_old)

            gridLocation = j;   % helps to locate the capital and tech nodes in the loop
            l_reshaped_update(j) = rbc_eqm_PI(P,G,gridLocation,l_reshaped_old); % solve labor using the function

    end

 
    diff_l = l_reshaped_update - l_reshaped_old;
    l_reshaped_old = l_reshaped_update;
    IterationStep = IterationStep + 1

end

toc

l_update = reshape(l_reshaped_update, size(G.s_grid,1),size(G.s_grid,2));


% given the solution for labor, consumption can be drived using contaporamous relation

for j = 1:G.z_dim
    for i = 1:G.k_pts
        z      = G.Z(j);
        k      = G.k_grid(i);
        c_update(i,j) = P.nnu/(1 - P.nnu)*(1 - l_update(i,j)) *(1 - P.aalpha) * exp(z)*k^(P.aalpha)*l_update(i,j)^(-P.aalpha);
    end
end

% plot the solution

figure

plot(G.k_grid,l_update)

figure

plot(G.k_grid,c_update)
