% this function solves the maximal value given k, z
% and the previously solved value function as future values in the Bellman Equations

function [v_max, c_star, l_star] = rbc_VI3(P,G,z,k,T_z,v_reshaped_old)

    % all possible discretized choice of labor
    % we first tried all possible values between 0 and 1
    % but then realize the solution lies between 0.3-0.4
    lpts   = 801;
    l_int  = linspace(0.3,0.4,lpts);

    % using static relation between consumption and labor from FOCs to find consumption
    c_int  =  P.nnu./(1 - P.nnu).*(1 - l_int).*(1 - P.aalpha).* exp(z).*k.^(P.aalpha).*l_int.^(-P.aalpha);

    % space for consumption grids
    kp_grid = zeros(lpts,1);
    v_grid  = zeros(lpts,1);
    
    % construct the next period capital gird (given consumption and labor choices)

    for i = 1:lpts
        kp_grid(i) = exp(z).*k.^P.aalpha.*l_int(i).^(1 - P.aalpha) + (1 - P.ddelta)*k - c_int(i);
    end

    % find the value grid (given consumption and labor choices)

    v_max = -inf;

    for i = 1:lpts
            c  = c_int(i);
            l  = l_int(i);
            kp = kp_grid(i); 
            vp = zeros(G.z_dim,1);
            % possible realizations of next period value, given the old value function grid
            for m = 1:G.z_dim
                vp(m) = allterp11(G.k_grid, kp, v_reshaped_old((m-1)*G.k_dim+1:m*G.k_dim));
            end 

            v_grid(i) = (c^P.nnu*(1 - l)^(1 - P.nnu))^(1 - P.ggamma)/(1 - P.ggamma) + P.bbeta * dot(T_z,vp);

            if v_grid(i) > v_max
                v_max  = v_grid(i);
                c_star = c;
                l_star = l;
            end 
    end 

end