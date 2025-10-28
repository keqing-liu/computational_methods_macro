% this function solves the coefficients associated with the Chebyshev polynomials 
% when solving a stochastic growth model

function ttheta = residual_fcn(P,G,ttheta_guess)

    options = optimset('Display','Iter','TolFun',10^(-15),'TolX',10^(-15));
    ttheta = fsolve(@notime_iter,ttheta_guess,options);

    function res = notime_iter(ttheta)

        residual_section = zeros(G.node_num*2,1);   % 后缀带section的theta，都是在给定某个z情况下的V和L的系数
        res = zeros(G.M*2,1);

        ttheta_V = ttheta(1:G.M,1);             % Coefficients for value function
        ttheta_L = ttheta(G.M+1:2*G.M,1);       % Coefficients for labor

        for z_index = 1:G.shock_num
    
            value = zeros(G.node_num,1);  % value for each capital nodes
            g_l   = zeros(G.node_num,1);  
            g_k   = zeros(G.node_num,1);
            g_c   = zeros(G.node_num,1);

            % 因为我们要选4个不同的k的值，所以每个对应了一个v，k，c和l
    
            ttheta_V_section = ttheta_V(((z_index-1)*G.node_num+1):z_index*G.node_num); % coefficients for value function 
            ttheta_L_section = ttheta_L(((z_index-1)*G.node_num+1):z_index*G.node_num); % coefficients for labor policy
    
            for k_index = 1:G.node_num % Loop 1 over collocation point on k
        
                value(k_index) = dot(ttheta_V_section,G.T_k(k_index,:));  % value function at each collocation points
                l = dot(ttheta_L_section,G.T_k(k_index,:));               % labor at each collocation points
                k = G.grid_k(k_index);

                % check if the value of labor is reasonable or not
                
                if(l<0.1)
                    l = 0.1;
                    disp('l break lower bound')
                elseif(l>0.9)
                    l = 0.9;
                    disp('l break upper bound')
                end
                
                g_l(k_index) = l;

                y = exp(G.Z(z_index))*k^P.aalpha*l^(1-P.aalpha);
                c = P.nnu/(1-P.nnu)*(1-P.aalpha)*y/l*(1-l);

                kp = y+(1-P.ddelta)*k-c;
                if(kp < G.k_min)
                    kp = G.k_min+0.01;
                    disp('kp break lower bound')
                elseif((kp > y+(1-P.ddelta)*k-c) || (kp > G.k_max))
                    kp = min(y+(1-P.ddelta)*k-c,G.k_max) - 0.01;
                    disp('kp break upper bound')
                end
            
                g_k(k_index) = kp;

%                c = y+(1-P.ddelta)*k-kp; % strange!
            
                if(c<0)
                    disp('warning: c < 0')
                    c = 10^(-10);
                end
            
                g_c(k_index) = c;

            end % Loop 1 over collocation point on k ends

            % scale k prime from [G.k_min,G.k_max] to [-1,1]
            g_k_scaled_down = (2*g_k-(G.k_min+G.k_max))/(G.k_max-G.k_min);
    
            % value of polynomials at each scaled k prime
            T_g_k = ones(G.node_num,G.node_num);
            T_g_k(:,2) = g_k_scaled_down;
            
            for i1=3:G.node_num
                T_g_k(:,i1) = 2*g_k_scaled_down.*T_g_k(:,i1-1)-T_g_k(:,i1-2);
            end
    
            % Calculate residual
            for k_index = 1:G.node_num % Loop 2 over collocation point on k
        
                vp = zeros(G.shock_num,1);
                temp = zeros(G.shock_num,1);
                lp = zeros(G.shock_num,1);
            
                for zp_index = 1:G.shock_num

                    ttheta_V_section = ttheta_V(((zp_index-1)*G.node_num+1):zp_index*G.node_num);
                    ttheta_L_section = ttheta_L(((zp_index-1)*G.node_num+1):zp_index*G.node_num);
                    vp(zp_index) = dot(ttheta_V_section,T_g_k(k_index,:));
                    lp(zp_index) = dot(ttheta_L_section,T_g_k(k_index,:));     

                    if(lp(zp_index)<0.1)
                        lp(zp_index) = 0.1;
                        disp('lp break lower bound')
                    elseif(lp>0.9)
                        lp(zp_index) = 0.9;
                        disp('lp break upper bound')
                    end

                    yp = exp(G.Z(zp_index))*g_k(k_index)^P.aalpha*lp(zp_index)^(1-P.aalpha);
                    cp = P.nnu/(1-P.nnu)*(1-P.aalpha)*yp/lp(zp_index)*(1-lp(zp_index));
                    kpp = yp+(1-P.ddelta)*g_k(k_index)-cp;

                    if(kpp<G.k_min)
                        kpp = G.k_min+0.01;
                        disp('kpp break lower bound')
                    elseif((kpp>yp+(1-P.ddelta)*g_k(k_index)-cp) || (kpp>G.k_max))
                        kpp = min(yp+(1-P.ddelta)*g_k(k_index)-cp,G.k_max) - 0.01;
                        disp('kpp break upper bound')
                    end

                    cp = yp+(1-P.ddelta)*g_k(k_index)-kpp;
                    if(cp<0)
                        disp('warning: cp < 0')
                        cp = 10^(-10);
                    end             

                    Ucp = ((cp^P.nnu*(1-lp(zp_index))^(1-P.nnu))^(1-P.ggamma))/cp;
                    Fkp = P.aalpha*exp(G.Z(zp_index))*g_k(k_index)^(P.aalpha-1)*lp(zp_index)^(1-P.aalpha);
                    temp(zp_index) = Ucp*(Fkp+1-P.ddelta);
            
                end

                euler_rhs = P.bbeta*dot(G.PI(z_index,:),temp);

                l = g_l(k_index);
                c = g_c(k_index);
                
                euler_lhs = (c^P.nnu*(1-l)^(1-P.nnu))^(1-P.ggamma)/c;
                bellman_rhs = (1-P.bbeta)*((c^P.nnu*(1-l)^(1-P.nnu))^(1-P.ggamma))/(1-P.ggamma)...
                              +P.bbeta*dot(G.PI(z_index,:),vp);
                bellman_lhs = value(k_index);

                residual_section(k_index) = euler_rhs - euler_lhs;
                residual_section(G.node_num+k_index) = bellman_rhs - bellman_lhs;

            end % Loop 2 over k ends
    
            res(((z_index-1)*G.node_num*2+1):z_index*G.node_num*2) = residual_section;

         end

      end

  end