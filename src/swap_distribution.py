"""Joint local-swap outcome distribution for P tensor |psi><psi|."""
import numpy as np

def swap_distribution(d):
 d=np.asarray(d,float)
 if d.shape!=(16,):raise ValueError("d must contain all 16 subset overlaps")
 return np.array([sum(((-1)**((I&K).bit_count()))*d[I] for I in range(16))/16 for K in range(16)])

def swap_moments(p):
 p=np.asarray(p,float)
 if p.shape!=(16,):raise ValueError("p must contain 16 joint swap probabilities")
 return np.array([sum(p[K]*((-1)**((I&K).bit_count())) for K in range(16)) for I in range(16)])
