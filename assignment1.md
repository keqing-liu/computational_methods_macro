### Assignment 1

1. The total factor productivity follows an AR(1) process:
\begin{equation}
    A_t = \rho A_{t-1} + \varepsilon_t, \quad \varepsilon_t \in N(0,\sigma_\varepsilon^2),
\end{equation}
where $\rho = 0.96$, $\sigma_\varepsilon = 0.0067$.
Show the `approximated probability density function' (frequency histogram)  of $A_t$ using simulation methods.


2. Given all codes that we have learned from value function iteration, how do the policy functions $c = d^1(k,z)$ and $l = d^2(k,z)$ look like? Edit the existing code. Find the policy function of $c$ and $l$ and plot them after $2000$ iterations. (**Note**: try to improve the code and make it more efficient!).

3. Consider the following neo-classical stochastic growth model. Agents have the following utility function
\begin{equation}
    \mathbb{E}_0 \sum_{t = 0}^{\infty} \left[ \beta^t \log C_t \right],
\end{equation} 
His budget constraint is given by
\begin{equation}
    C_t + K_{t+1}  = e^{Z_t} K_t^{\alpha}
\end{equation}
where $K_t$ is physical capital used for production in period $t$, and $Z_t$ is a stochastic process for technology:
\begin{equation}
    Z_t = \rho_z Z_{t-1} + \varepsilon_t.
\end{equation}

    3.1. Use the guess-and-verify method to find the analytical solution of the model.
  
    3.2. Suppose $\beta = 0.95$, $\alpha = 0.3$, $\rho_z = 0.91$, $\sigma_\varepsilon = 0.01$. If we want to solve the model numerically using value function iteration (VFI), how do the policy function and policy value function look like? (i.e., explain the structure of the solution without getting the actual solution.)

    3.3. Write a script file that executes the VFI given the parameter values in (b) when considering $9$ possible realizations of technology $Z$. Plot the analytical solution and the iterated solution of $c$ after $10$, $100$, and $1000$ iterations in one figure. (**Note:** You can use the function ```tauchen.m``` and ```allterp11.m```)

    3.4. Suppose the initial capital and technology is at their steady states. Run the simulation of the above model for $20000$ period. Drop the first $1000$ observations, show the distribution of capital in the simulation. What information we can obtain from the distribution? Is the choice of state space of capital good enough? Explain.
