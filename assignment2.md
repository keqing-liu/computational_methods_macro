
### Assignment 2

1. Edit the original code ```chebyshev.m```, finish the code for solving the stochastic growth model by projection methods (Chebyshev polynomials) to find the decision rules for consumption $C_t$, output $Y_t$, and the next period capital $K_{t+1}$. Plot these solutions for the state space region of $[75\% \bar{K}, 125\% \bar{K}]$ and for different technology nodes $\{Z_1, Z_2, Z_3, Z_4, Z_5 \}$ (one variable each in separate figures).

2. Change the original code ```chebyshev.m``` so that it can achieve the following function: It solves the coefficients for 3rd-order Chebyshev polynomials first (which is what the current code does), and then use the solution as input to solve the coefficients for 14th-order Chebyshev polynomials. Specifically, solve the coefficients of $\theta^{V,j}_i$ and $\theta^{l,j}_i$ for
$$
V^j(K_t| \theta^{V,j}) = \sum_{i = 0}^{14} \theta_i^{V,j} T_i(K_t), \quad  l^j(K_t| \theta^{l,j}) = \sum_{i = 0}^{14} \theta_i^{l,j} T_i(K_t).
$$

3. Calculate and compare the Euler error for the state space region of $[75\% \bar{K}, 125\% \bar{K}]$ for the solutions of 3rd-order and 14th-order Chebyshev polynomials by the projection method with orthogonal collocation.

