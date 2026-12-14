import numpy as np
def coupling(epsilon, k=1.75, weighted=True):
    """F_ij: H_ij=F_ij*S_ij; YAeHMOP weighted formula."""
    eps=np.asarray(epsilon,dtype=float)
    total=eps[:,None]+eps[None,:]
    if weighted:
        ratio=np.divide(eps[:,None]-eps[None,:],total,
                        out=np.zeros_like(total),where=np.abs(total)>1e-12)
        if np.any((np.abs(total)<=1e-12) & (~np.eye(len(eps),dtype=bool))):
            raise ValueError("Weighted formula is singular because epsilon_i + epsilon_j = 0")
        d2=ratio**2
        return .5*total*(k+d2+(1-k)*d2**2)
    return .5*k*total

