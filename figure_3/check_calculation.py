#!/usr/bin/env python3
"""Numerical checks for the elastic-dipole calculation."""
from pathlib import Path
import numpy as np
import make_strain_dipole_orientation_figure as model

def green(r):
    d=np.linalg.norm(r)
    return (1.8*np.eye(3)/d+np.outer(r,r)/d**3)/(16*np.pi*.7)

def main():
    r=np.array([1.1,.7,.3])
    step=1e-4
    fd=np.zeros((3,3,3,3))
    for j in range(3):
        for l in range(3):
            a=np.eye(3)[j]*step
            b=np.eye(3)[l]*step
            fd[:,:,j,l]=(green(r+a+b)-green(r+a-b)-green(r-a+b)+green(r-a-b))/(4*step**2)
    np.testing.assert_allclose(model.kelvin_green_second_derivative(r),fd,atol=3e-9,rtol=1e-4)
    print("PASS: Kelvin Hessian agrees with independent finite differences")
    data=np.load(Path(__file__).parent/"outputs"/"strain_dipole_realization.npz")
    J=data["couplings"]
    np.testing.assert_allclose(J,J.T)
    np.testing.assert_allclose(np.diag(J),0)
    np.testing.assert_allclose(np.linalg.eigvalsh(data["delta_p"]),np.tile([-.4,-.4,1.],(36,1)),atol=1e-14)
    for state,fields in [(data["zero_field_state"],data["local_fields"]),
                         (data["strained_state"],data["local_fields"]+data["applied_bias"])]:
        assert np.min(-2*state*(J@state-fields))>=-1e-10
    print("PASS: tensor eigenvalues, coupling reciprocity, and single-flip stability")

if __name__=="__main__": main()
