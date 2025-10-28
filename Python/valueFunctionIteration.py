# this is a python version of code that solves the baseline RBC model by value function iteration method
# just for learning how to use python

import numpy as np
from dataclasses import dataclass, field
from typing import Optional
from scipy.stats import norm

# construct dict variable for parameters, same as the struct variable in MATLAB

@dataclass
class Parameters:
    # Technology and preferences
    alpha: float = 0.3       # capital Share
    beta:  float = 0.991     # discount factor
    delta: float = 0.0196    # depreciation
    
    gamma: float = 5          # preference parameters 
    
    # Productivity shocks
    lambda_: float = 0.95     # productivity shock persistence
    sigma: float = 0.007      # S.D. of the productivity shock Z  
    
    # to calculate 
    nu: float = None          # labor related parameters

@dataclass
class SteadyState:
    """稳态值类"""
    l_ss: float = None  # 稳态劳动
    k_ss: float = None  # 稳态资本
    c_ss: float = None  # 稳态消费
    v_ss: float = None  # 稳态价值函数


def compute_steady_state(P: Parameters) -> SteadyState:
    """计算经济模型的稳态值"""
    SS = SteadyState()
    
    # 计算稳态值
    SS.l_ss = 1/3
    SS.k_ss = (((1 - P.beta * (1 - P.delta)) / 
               (P.alpha * P.beta)) ** (1/(P.alpha - 1)) * SS.l_ss)
    
    SS.c_ss = ((SS.k_ss ** P.alpha) * (SS.l_ss ** (1 - P.alpha)) - 
              P.delta * SS.k_ss)
    
    # 计算并存储nu参数
    denominator = ((1 - P.alpha) * SS.k_ss ** P.alpha * 
                  SS.l_ss ** (-P.alpha) * (1 - SS.l_ss) + SS.c_ss)
    P.nu = SS.c_ss / denominator
    
    SS.v_ss = (((SS.c_ss ** P.nu * (1 - SS.l_ss) ** (1 - P.nu)) ** 
               (1 - P.gamma)) / (1 - P.gamma))
    
    return SS

@dataclass
class Grids:
    """网格参数类"""
    k_ss: float  # 需要传入稳态资本值
    pRange_k_grid: float = 0.9
    k_pts: int = 41
    z_dim: int = 5
    
    # 这些属性将在初始化后计算
    k_min: Optional[float] = field(init=False)
    k_max: Optional[float] = field(init=False)
    k_grid: Optional[np.ndarray] = field(init=False)
    k_dim: Optional[int] = field(init=False)
    
    def __post_init__(self):
        SS = SteadyState()
        """初始化后自动计算相关网格参数"""
        self.k_min = (1 - self.pRange_k_grid) * self.k_ss
        self.k_max = (1 + self.pRange_k_grid) * self.k_ss
        self.k_grid = np.linspace(self.k_min, self.k_max, self.k_pts)
        self.k_dim = self.k_pts

def tauchen(N, mu, rho, sigma, m):

    a = (1 - rho) * mu
    unconditional_std = np.sqrt(sigma**2 / (1 - rho**2))
    
    # Create grid for Z
    Z_max = m * unconditional_std
    Z_min = -Z_max
    zstep = (Z_max - Z_min) / (N - 1)
    
    # Create grid using vectorized operations (代替循环)
    Z = np.linspace(Z_min, Z_max, N) + a / (1 - rho)
    
    # Precompute the common term for all probabilities
    centered_Z = Z - a - rho * Z[:, np.newaxis]  # 创建 N×N 矩阵
    
    # Vectorized probability calculation
    Zprob = np.zeros((N, N))
    
    # 所有中间状态的上下边界
    upper_bounds = (centered_Z + zstep/2) / sigma
    lower_bounds = (centered_Z - zstep/2) / sigma
    
    # 计算所有状态的累积概率
    upper_probs = norm.cdf(upper_bounds)
    lower_probs = norm.cdf(lower_bounds)
    
    # 中间状态的概率
    Zprob = upper_probs - lower_probs
    
    # 修正第一个和最后一个状态
    # 第一个状态 (k=0)
    Zprob[:, 0] = norm.cdf((Z[0] - a - rho * Z + zstep/2) / sigma)
    
    # 最后一个状态 (k=N-1)
    Zprob[:, -1] = 1 - norm.cdf((Z[-1] - a - rho * Z - zstep/2) / sigma)
    
    # 确保概率和为1（数值稳定性）
    Zprob /= Zprob.sum(axis=1, keepdims=True)
    
    return Z, Zprob 


if __name__ == "__main__":
    # 初始化参数
    P = Parameters()
    
    # 计算稳态
    SS = compute_steady_state(P)
    
    G = Grids(k_ss=SS.k_ss)  # 自动计算所有网格参数

    Z, Zprob = tauchen(G.z_dim, 0, P.lambda_, P.sigma, 3)

    # 
    print("参数:")
    print(f"alpha: {P.alpha}, beta: {P.beta}, gamma: {P.gamma}, {P.nu:.6f}")
    
    print("\n稳态值:")
    print(f"资本 k_ss: {SS.k_ss:.6f}")
    print(f"消费 c_ss: {SS.c_ss:.6f}")
    print(f"劳动 l_ss: {SS.l_ss:.6f}")
    print(f"价值 v_ss: {SS.v_ss:.6f}")

    print("网格参数:")
    print(f"k范围: [{G.k_min:.2f}, {G.k_max:.2f}]")
    print(f"网格点数: {G.k_pts}")
    print(f"z维度: {G.z_dim}")
    print(f"前5个网格点: {G.k_grid[:5]}")

    print("State values (Z):")
    print(Z)
    print("\nTransition matrix (Zprob):")
    print(Zprob)
    print("\nRow sums (should be 1):")
    print(Zprob.sum(axis=1))

