#!/usr/bin/env python3
"""Small proof of concept: solve manufactured flat-space Poisson equations.

This solves one smooth scalar Fourier mode at a time using a dense matrix and
the experimental axis-regular variables in regular_basis_experiment.py. It is
NOT the coupled Einstein--Proca constraint solver and produces NO physical
initial data. Its fixed small resolutions deliberately limit runtime and memory.
Only NumPy is required; OPENBLAS_NUM_THREADS=1 can avoid oversubscription.
"""
import numpy as np
from numpy.polynomial import chebyshev as cheb
from regular_basis_experiment import (B, WIDTH, X_CENTER, analytic_cartesian,
                                      check_analytic_laplacian, coefficients, evaluate)


def collocation(n, mode, power=None):
    nodes=-np.cos(np.pi*(np.arange(n)+.5)/n)
    vander=cheb.chebvander(nodes,n-1)
    inverse=np.linalg.inv(vander)
    basis=np.eye(n)
    first=cheb.chebval(nodes,cheb.chebder(basis,1,axis=0)).T @ inverse
    second=cheb.chebval(nodes,cheb.chebder(basis,2,axis=0)).T @ inverse
    identity=np.eye(n)
    DA=np.kron(first,identity)
    DE=np.kron(identity,first)
    DAA=np.kron(second,identity)
    DEE=np.kron(identity,second)
    A,E=np.meshgrid(nodes,nodes,indexing='ij')
    s=(A.ravel()+1)/2
    eta=E.ravel()
    xi=(1+s)/(1-s)
    # U=rho**mode*f.  Since rho grows like r, f must fall as at
    # least r**(-mode-1) to make U decay at infinity.
    power=mode+1 if power is None else power
    pref=(1-s)**power
    prefA=-.5*power*(1-s)**(power-1)
    prefAA=(.25*power*(power-1)*(1-s)**(power-2) if power>1 else np.zeros_like(s))
    fA=np.diag(prefA)+pref[:,None]*DA
    fAA=np.diag(prefAA)+2*prefA[:,None]*DA+pref[:,None]*DAA
    fE=pref[:,None]*DE
    fEE=pref[:,None]*DEE
    fxi=(1-s)[:,None]**2*fA
    fxixi=(1-s)[:,None]**4*fAA-(1-s)[:,None]**3*fA

    # Regularity at each focus requires f_xi = +/- f_eta.  The two
    # equations are appended to (not substituted for) the interior PDEs.
    rows=[]
    for sign in (-1,1):
        va=cheb.chebvander(np.array([-1.]),n-1)[0] @ inverse
        da=cheb.chebval(-1.,cheb.chebder(basis,1,axis=0)) @ inverse
        ve=cheb.chebvander(np.array([float(sign)]),n-1)[0] @ inverse
        de=cheb.chebval(float(sign),cheb.chebder(basis,1,axis=0)) @ inverse
        rows.append(np.kron(da-.5*power*va,ve)-sign*np.kron(va,de))
    return nodes,s,xi,eta,fxi,fxixi,fE,fEE,np.array(rows)


def check_offgrid(nodes, solution, mode):
    # Same points for every spectral grid, including near the empty focus.
    x,rho=np.meshgrid(np.array([-2.5,-2.1,-2.,-1.9,-1.,0.,1.9]),
                      np.array([.001,.01,.1,.25,.5,1.]),indexing='ij')
    rplus=np.hypot(x-B,rho)
    rminus=np.hypot(x+B,rho)
    xi=(rplus+rminus)/(2*B)
    eta=(rminus-rplus)/(2*B)
    s=(xi-1)/(xi+1)
    n=len(nodes)
    g,gA,gAA,gE,gEE=evaluate(coefficients(nodes,solution.reshape(n,n)),2*s-1,eta)
    power=mode+1
    pref=(1-s)**power
    prefA=-.5*power*(1-s)**(power-1)
    prefAA=.25*power*(power-1)*(1-s)**(power-2) if power>1 else np.zeros_like(s)
    f=pref*g
    fA=prefA*g+pref*gA
    fAA=prefAA*g+2*prefA*gA+pref*gAA
    fxi=(1-s)**2*fA
    fxixi=(1-s)**4*fAA-(1-s)**3*fA
    lap=rho**mode*((xi*xi-1)*fxixi+2*(mode+1)*xi*fxi
        +(1-eta*eta)*pref*gEE-2*(mode+1)*eta*pref*gE)/(B*B*(xi*xi-eta*eta))
    truth,truth_lap=analytic_cartesian(x,rho,0*rho,mode)
    value_error=float(np.sqrt(np.mean((rho**mode*f-truth)**2)))
    equation_error=float(np.sqrt(np.mean((lap-truth_lap)**2)))
    return value_error,equation_error


def solve_dense(operator, corner, source, row_equilibrate=False):
    # Enforce focus conditions as exact linear constraints, then
    # minimize the PDE residual in their nullspace. Column equilibration
    # helps with the compactified coordinate's uneven scales.
    column_scale=np.linalg.norm(np.vstack((operator,corner)),axis=0)
    scaled_corner=corner/column_scale
    q,_=np.linalg.qr(scaled_corner.T,mode='complete')
    nullspace=q[:,corner.shape[0]:]
    scaled_operator=operator/column_scale
    if row_equilibrate:
        row_scale=np.linalg.norm(scaled_operator,axis=1)
        scaled_operator=scaled_operator/row_scale[:,None]
        source=source/row_scale
    matrix=scaled_operator @ nullspace
    solution,_,rank,_=np.linalg.lstsq(matrix,source,rcond=1e-17)
    return (nullspace @ solution)/column_scale,rank


def main():
    check_analytic_laplacian()
    measurements={0:[],1:[]}
    print('Artificial flat-space scalar Poisson problems, with m=0 and m=1 angular modes.')
    print('The two corner regularity equations are enforced in a dense constrained least-squares solve.')
    for n in (8,12,16):
        for mode in (0,1):
            nodes,s,xi,eta,fxi,fxixi,fE,fEE,corner=collocation(n,mode)
            x=B*xi*eta
            r2=B*B*(xi*xi-1)*(1-eta*eta)
            gaussian=np.exp(-WIDTH*((x-X_CENTER)**2+r2))
            h2=B*B*(xi*xi-eta*eta)
            operator=((xi*xi-1)[:,None]*fxixi+2*(mode+1)*xi[:,None]*fxi
                      +(1-eta*eta)[:,None]*fEE-2*(mode+1)*eta[:,None]*fE)/h2[:,None]
            source=(4*WIDTH**2*((x-X_CENTER)**2+r2)-6*WIDTH-4*mode*WIDTH)*gaussian
            solution,rank=solve_dense(operator,corner,source)
            if rank != n*n-2:
                raise AssertionError('The experimental matrix is numerically rank deficient at n={}'.format(n))
            residual=float(np.sqrt(np.mean((operator@solution-source)**2)))
            corner_error=float(np.max(np.abs(corner@solution)))
            value_error,equation_error=check_offgrid(nodes,solution,mode)
            measurements[mode].append((value_error,equation_error))
            print('n={:2d} m={} collocation residual={:.3e} corner={:.3e} '
                  'off-grid field error={:.3e} off-grid equation error={:.3e}'.format(
                  n,mode,residual,corner_error,value_error,equation_error),flush=True)
    for mode,values in measurements.items():
        if not (values[-1][0]<values[0][0] and values[-1][1]<values[0][1]):
            raise AssertionError('Off-grid errors did not improve for m={}'.format(mode))
    print('Off-grid errors decreased in these scalar problems; the vector, curved, nonlinear and puncture equations remain untested.')


if __name__=='__main__':
    main()
