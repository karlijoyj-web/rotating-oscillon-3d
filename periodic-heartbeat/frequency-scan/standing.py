"""Time-symmetric exterior for the spherical background, with a fixed phase per open channel."""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

import background as bg


def fit(r, initial, k, omega, force, curvature):
    h = r[0]
    n = len(r)
    frequency = omega*np.arange(1,2*k,2)
    phase = (np.arange(max(96,6*k))+.5)*np.pi/(2*max(96,6*k))
    cos = bg.cosines(phase,k)
    proj = 2*cos/len(phase)
    values = np.zeros((n,k))
    values[:,:initial.shape[1]] = initial
    linear = (sparse.kron(bg.laplacian(n,h,order=2),sparse.eye(k),format="csr")
              + sparse.diags(np.tile(frequency**2,n))).tolil()
    # For u=r*phi, each open channel is proportional to cos(k*r) outside;
    # this is the real part of the free outgoing spherical Green function.
    # Impose the two-point Wronskian without division near a cosine node.
    for j, f in enumerate(frequency):
        if f < 1:
            prev, last = -np.exp(-np.sqrt(1-f*f)*h), 1.
        else:
            wave = np.sqrt(f*f-1.)
            prev, last = -np.cos(wave*r[-1]), np.cos(wave*r[-2])
        row = (n-1)*k+j
        linear.rows[row] = [row-k,row]
        linear.data[row] = [prev/h,last/h]
    linear = linear.tocsc()

    def residual(a):
        phi = (a/r[:,None]) @ cos.T
        source = r[:,None]*(force(phi) @ proj)
        source[-1] = 0.
        return (linear @ a.ravel()).reshape(n,k) - source

    for _ in range(40):
        error = residual(values)
        if np.max(abs(error)) < 3e-10:
            return values
        phi = (values/r[:,None]) @ cos.T
        derivative = (curvature(phi)[:,None,:]*proj.T) @ cos
        derivative[-1] = 0.
        jac = linear-sparse.block_diag(derivative,format="csc")
        correction = spsolve(jac,-error.ravel(),permc_spec="NATURAL").reshape(n,k)
        old = np.linalg.norm(error)
        for power in range(16):
            trial = values+(.5**power)*correction
            if np.linalg.norm(residual(trial)) < old:
                values = trial
                break
        else:
            raise ValueError(f"Standing-tail Newton stalled at harmonic count {k}: {old:.6g}")
    raise ValueError(f"Standing-tail Newton did not converge with {k} harmonics")
