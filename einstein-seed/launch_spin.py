"""ADM angular momentum of the smooth conformally flat maximal launch."""
import argparse
import json
import numpy as np
from scipy.integrate import quad
p=argparse.ArgumentParser();p.add_argument('--kick',type=float,default=-.15)
p.add_argument('--G',type=float,default=.000085);p.add_argument('--adm',type=float,required=True)
a=p.parse_args()
# Rotation about z is a conformal Killing vector of the initial metric. The
# trace-free momentum constraint leaves J_geom = -G int phat d_phi(field) d^3x.
scale=2/25
gaussian=np.pi**1.5/(4*scale**3.5)
# Independent spherical integral: angular average x^2 y^2 / r^4 = 1/15.
check=4*np.pi/15*quad(lambda r:r**6*np.exp(-scale*r*r),0,np.inf)[0]
np.testing.assert_allclose(gaussian,check,rtol=1e-11)
J=-np.sign(a.kick)*a.G*.55*a.kick**2*8/256*gaussian
print(json.dumps(dict(kick=a.kick,G=a.G,ADM_mass_length=a.adm,ADM_J_length_squared=J,
                      a_star_total=J/a.adm**2),indent=2))
