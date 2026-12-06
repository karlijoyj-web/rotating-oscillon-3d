"""Frequency-domain check with outgoing/decaying free-space exterior channels."""

import numpy as np
from scipy import sparse
from scipy.interpolate import CubicSpline
from scipy.optimize import root
from scipy.sparse.linalg import spsolve

from background import OMEGA, PERIOD, cosines, curvature


def outgoing_ratio(s, channels, radius, h, omega=OMEGA):
    # u=r*delta_phi_2 outside the matching sphere. Positive Re(s)
    # selects the retarded branch by analytic continuation from a Laplace transform.
    z = s + 2j * omega * channels
    k = np.sqrt(1 + z*z)
    # Across zero growth keep the open channels on the retarded sheet.
    # Closed channels retain their exponentially decreasing radial solution.
    reverse = (abs(z.imag) > 1) & (k.imag * z.imag < 0)
    k = np.where(reverse, -k, k)
    kr = k * radius
    next_kr = k * (radius + h)
    return np.exp(-k*h) * (1 + 3/next_kr + 3/next_kr**2) / (1 + 3/kr + 3/kr**2)


def pole(bg_r, a, radius, h, sidebands, seed_s, taper=4.0, *,
         omega=OMEGA, curvature_fn=curvature, allow_decay=False):
    r = h * np.arange(1, round(radius/h) + 1)
    modes = np.arange(-sidebands, sidebands+1)
    n = len(modes)
    # Interpolate the regular u through its zero at the origin.
    coefficients = CubicSpline(np.r_[0., bg_r], np.vstack([np.zeros(a.shape[1]), a]),
                               axis=0)(r) / r[:, None]
    phases = np.arange(1024) * np.pi/1024
    v = curvature_fn(coefficients @ cosines(phases, a.shape[1]).T)
    if taper:
        blend = np.clip((r - (radius-taper))/taper, 0, 1)
        window = (1 + np.cos(np.pi*blend))/2
        v = 1 + window[:, None] * (v - 1)
    fourier = np.fft.rfft(v, axis=1)/len(phases)
    assert np.max(np.abs(fourier.imag)) < 1e-11
    coupling = fourier.real[:, np.abs(modes[:, None]-modes)]
    size = len(r) * n
    operator = sparse.diags([np.ones(size-n), np.repeat(-2-6*h*h/r**2, n), np.ones(size-n)],
                            [-n,0,n],shape=(size,size),format="csc") / h**2
    operator -= sparse.block_diag(coupling, format="csc")
    anchor = (round(3/h)-1)*n + sidebands
    keep = np.arange(size) != anchor
    row_errors = []

    def evaluate(x, return_mode=False):
        s = complex(*x)
        diagonal = -np.tile((s + 2j*omega*modes)**2, len(r))
        diagonal[-n:] += outgoing_ratio(s,modes,radius,h,omega) / h**2
        matrix = operator + sparse.diags(diagonal,format="csc")
        vector = np.empty(size,complex)
        vector[anchor] = 1
        vector[keep] = spsolve(matrix[keep,:][:,keep], -matrix[keep,anchor].toarray().ravel(),
                               permc_spec="NATURAL")
        error = matrix @ vector
        row_errors.append(max(abs(error)))
        if return_mode:
            return vector.reshape(len(r),n)
        return np.array([error[anchor].real,error[anchor].imag])

    fit = root(evaluate, [seed_s.real,seed_s.imag], tol=1e-10)
    vector = evaluate(fit.x,return_mode=True)
    if not fit.success or row_errors[-1] > 1e-7 or (fit.x[0] <= 0 and not allow_decay):
        raise RuntimeError(f"Outgoing root: {fit.message}, residual {row_errors[-1]}, exponent {fit.x}")
    s = complex(*fit.x)
    return {"background_radius": bg_r[-1]+bg_r[0], "background_spacing": bg_r[0],
            "background_harmonics": a.shape[1],
            "match_radius":radius, "taper":taper,"spacing":h,"sidebands_each_side":sidebands,
            "growth_per_time":s.real,"frequency":s.imag,"multiplier_per_beat":np.exp(s.real*2*np.pi/omega),
            "max_equation_residual":row_errors[-1]},vector


def mode_current(result, modes, detector=15):
    h = result["spacing"]
    r = h*np.arange(1,len(modes)+1)
    j = round(detector/h)-1
    bands = np.arange(-result["sidebands_each_side"],result["sidebands_each_side"]+1)
    s = result["growth_per_time"] + 1j*result["frequency"]
    z = s + 2j*OMEGA*bands
    time = np.linspace(0,PERIOD,2049)
    factors = np.exp(z[:,None]*time)
    # J = B*p_A - A*p_B; F = A*B_r - B*A_r for A+iB.
    weights = np.where(r<detector,1.0,np.where(np.isclose(r,detector),0.5,0.0))
    def spin(t):
        q=modes @ np.exp(z*t)
        p=modes @ (z*np.exp(z*t))
        return -h*np.dot(weights,(q.conj()*p).imag)

    derivative=(modes[j+1]-modes[j-1])/(2*h)
    at=modes[j] @ factors
    flux=(at.conj()*(derivative @ factors)).imag
    start=spin(0)
    delta=spin(PERIOD)/start-1
    integral=np.trapezoid(flux,time)/start
    return {"detector":detector,"spin_start":1.0,"spin_change":delta,
            "integrated_outward_flux":integral,"fractional_closure":abs(delta+integral)/abs(delta)}
