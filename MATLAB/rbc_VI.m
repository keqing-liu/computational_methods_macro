% this function solves the maximal value given k, z
% and the previously solved value function as future values in the Bellman Equations

function [v_max, c_star, l_star] = rbc_VI(P,G,z,k,T_z,v_old)

    % all possible discretized choice of labor
    l_int  = [0.02:0.02:1];
    % number of grid points
    lpts   = length(l_int);
    % the corresponding feasible consumption at maximum
    c_max = exp(z).*k.^P.aalpha.*l_int.^(1 - P.aalpha) + (1 - P.ddelta).*k;
    % space for consumption grids
    cpts  = 31;
    c_grid = zeros(cpts,lpts);
    kp_grid = zeros(cpts,lpts);
    v_grid = zeros(cpts,lpts);
    
    % construct feasible consumption grid and next period capital gird (given consumption and labor choices)

    for i = 1:lpts
        c_grid(:,i)= linspace(0,c_max(i),cpts);
        kp_grid(:,i) = exp(z).*k.^P.aalpha.*l_int(i).^(1 - P.aalpha) + (1 - P.ddelta)*k - c_grid(:,i);
    end

    % find the value grid (given consumption and labor choices)

    v_max = -inf;

    for i = 1:lpts
        for j = 1:cpts
            c  = c_grid(j,i);
            l  = l_int(i);
            kp = kp_grid(j,i);
            
            
            vp = zeros(G.z_dim,1);
            for m = 1:G.z_dim
                vp(m) = allterp11(G.k_grid, kp, v_old(:,m));
            end 

            v_grid(j,i) = (c^P.nnu*(1 - l)^(1 - P.nnu))^(1 - P.ggamma)/(1 - P.ggamma) + P.bbeta * dot(T_z,vp);

            if v_grid(j,i) > v_max
                v_max  = v_grid(j,i);
                c_star = c;
                l_star = l;
            end 
        end 
    end 

end