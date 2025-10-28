% this function solves the current labor decision when doing time iteration
% taking as given the state values (capital and tech)
% we take the previously derived labor solution grid as input to calculate
% expecations, which is the core algorithm of time iteration

% kl, xmu

% ------------------------------------------------------------------------

function l_update = rbc_eqm_PI(P,G,gridLocation,l_reshaped_grid)

    % this is the option setting for fsolve function! not necessary!
    options = optimset('Display','off','TolFun',10^(-15),'TolX',10^(-15));
 
    % we use gridLocation to find the nodes of state space we consider in the loop

%     if mod(gridLocation,length(G.k_grid)) ==0
%         k = G.k_grid(end);
%         z   = G.Z(gridLocation/length(G.k_grid));
%         T_z = G.PI(gridLocation/length(G.k_grid),:);
%     else
%         k   = G.k_grid(mod(gridLocation,length(G.k_grid)));
%         z   = G.Z((gridLocation - mod(gridLocation,length(G.k_grid)))/length(G.k_grid) + 1);
%         T_z = G.PI((gridLocation - mod(gridLocation,length(G.k_grid)))/length(G.k_grid) + 1,:);
%     end 

    [k_ind, z_ind] = ind2sub(size(G.s_grid),gridLocation);
    k = G.k_grid(k_ind);
    z   = G.Z(z_ind);
    T_z = G.PI(z_ind,:);    
       
    l_old = 1/3;
    % l_old = l_reshaped_grid(gridLocation);

    % z, k is the states of productivity and capital on the grid point
    % T_z is the transition probability for the next period productivity when the current TFP is z
    % l_old is the previous solution of labor, which is used as an starting point of fsolve function

    % we use the fsolve function to find the soluton using "solve_rbc_eqm2" function, which is defined below
    l_update = fsolve(@solve_rbc_eqm2,l_old,options);
    
    % the following solution helps to find the solution of labor that
    % satisfies the Euler equation of equilibrium condition.

    % the following function takes labor as input to find the residual of Euler equation

    function eqm = solve_rbc_eqm2(l)
    
        c = P.nnu/(1 - P.nnu)*(1 - l)*(1 - P.aalpha) * exp(z)*k^(P.aalpha)*l.^(-P.aalpha);
        dUdC = (c^P.nnu * (1 -l)^(1 - P.nnu))^(-P.ggamma)*P.nnu*(1 - l)^(1 - P.nnu) * c^(P.nnu -1);
        y    = exp(z)*k^P.aalpha*l^(1 - P.aalpha);
        kp   = y + (1 - P.ddelta)*k - c;

        % following code is to check if the next period capital locates out of the state space
        if(kp < G.k_min)
            kp = G.k_min+0.00001;
            disp('kp break lower bound')
        elseif((kp > y+(1-P.ddelta)*k-c) || (kp > G.k_max))
            kp = min(y+(1-P.ddelta)*k-c,G.k_max)-0.00001;
            disp('kp break upper bound')
        end

        % use linear interpolation to find the approximated value of labor (for the next period)
        lp = zeros(G.z_dim,1);
        cp = zeros(G.z_dim,1);
        for m = 1:G.z_dim
            lp(m) = allterp11(G.k_grid, kp, l_reshaped_grid((length(G.k_grid)*(m-1)+1):length(G.k_grid)*m));
            cp(m) = P.nnu/(1 - P.nnu)*(1 - lp(m)) *(1 - P.aalpha) * exp(G.Z(m))*kp^(P.aalpha)*lp(m).^(-P.aalpha);
        end

        dUdCp = (cp.^P.nnu .* (1 -lp).^(1 - P.nnu)).^(-P.ggamma).*P.nnu.*(1 - lp).^(1 - P.nnu) .* cp.^(P.nnu -1);
        mpcp = (exp(G.Z').* (P.aalpha .* kp^(P.aalpha - 1) .* lp.^(1 - P.aalpha)) + 1 - P.ddelta).*dUdCp;
        
        % the residual of the Euler equation: LHS - RHS
        % fsolve find the zero points of eqm, i.e., when labor satisfies the Euler equation
        eqm = dUdC - P.bbeta * dot(mpcp,T_z); 

    end
    
end