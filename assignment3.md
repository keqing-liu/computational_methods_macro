### Assignment 3: Kiyotaki-Moore Model

Consider a discrete time, infinite horizon economy, populated by entrepreneurs and patient households, infinitely lived and of measure one. Households consume, work, and demand housing. They maximize the following utility function:
$$
E_{t}\sum_{\tau =t}^{\infty }\beta ^{\tau -t}\left( \ln C_{\tau} + \eta \ln H_{\tau}  -\frac{\chi }{1+\varphi }L_{\tau }^{1+\varphi}\right)
$$
where $E_t$ is the expectation operator, $\beta$ is the discount factor, $C_t$ is consumption at t, $H_t$ denotes the holdings of housing, $L_t$ are hours of work (households work for the entrepreneurs). Their budget constraint is given by
$$
C_{t}+B_{t+1} + Q_t H_{t}  =W_{t} L_{t}+T_{t} +R_{t}B_{t} + Q_t H_{t-1},
$$
where $B_{t+1}$ is their saving in bond issued by entrepreneurs and $R_t$ is the gross interest rate, $Q_t$ is the price of housing, $W_t$ is the wage rate.

Entrepreneurs produce a homogeneous good, hiring household labor and combining it with collateralizable housing. 
$$
Y^{\prime}_t = A_t H_{t-1}^{\prime \alpha} L_t^{ 1 - \alpha},
$$
where $ H_{t-1}^{\prime}$ is the housing owned by entrepreneurs at the end of period $t-1$.
As in Kiyotaki and Moore (1997), we assume a limit on the debt obligations of the entrepreneurs.
Suppose that, if borrowers repudiate their debt obligations, the lenders can repossess the borrowers’ housing by paying a proportional transaction cost $(1 - m) E_t Q_{t+1}H^{\prime}_t$. In this case the maximum amount $B_{t+1}$ that an entrepreneur can borrow is bound by
$$
B_{t+1} \leq m E_t \frac{Q_{t+1} H^{\prime}_t}{R_{t+1}},
$$ 
where $m$ is the loan-to-value ratio (parameter).

To ensure that entrepreneurs will not postpone consumption and quickly accumulate wealth so that they are completely self-financed and the borrowing constraint becomes nonbinding, we assume that entrepreneurs discount the future more heavily than households, $\beta^{\prime}<\beta$. They maximize:
$$
E_{t}\sum_{\tau =t}^{\infty }\beta ^{\prime  \tau -t}\left( \ln C^{\prime}_{\tau} \right),
$$
subject to the technology constraint, the borrowing constraint, and the following flow of funds constraint:
$$
Y^{\prime}_{t}+B_{t+1} + Q_t H^{\prime}_{t-1} =  C^{\prime}_t +  R_{t}B_{t} + Q_t H^{\prime}_{t}  + W_{t} L_{t},
$$
Suppose the housing supply is fixed and normalized to one $\bar{H} = 1$.

1. Suppose the borrowing constraint is binding. Derive the optimality conditions for households and entrepreneurs. 
2. Find the market clearing conditions and list the system of equations.
3. Suppose $\alpha = 0.3$, $\beta = 0.99$, $\beta^{\prime} = 0.975$, $m = 0.85$, $\eta = 3$, $\chi = 1$, $\varphi = 0.3$, and the log-deviation of the TFP level follows and AR(1) process: $\hat{A}_t = \rho \hat{A}_{t-1} + \epsilon_t $, where $\rho = 0.95$, $\sigma_\epsilon = 0.007$. Solve the model numerically and show the impulse response of the key variables to a one-standard-deviation increase in the total factor productivity. 

