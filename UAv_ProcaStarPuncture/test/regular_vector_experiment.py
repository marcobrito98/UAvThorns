#!/usr/bin/env python3
"""Experimental flat vector-constraint solve with a manufactured solution.

This solves one specially chosen, axisymmetric vector problem by three scalar
Poisson solves and checks it with independent 3D Cartesian finite differences.
It is NOT the curved, nonlinear Einstein--Proca solver and does NOT generate
physical initial data. The artificial source's known asymptotic falloffs are
used explicitly; they are not a general boundary prescription. Requires NumPy.

Example: OPENBLAS_NUM_THREADS=1 python3 test/regular_vector_experiment.py
Dense matrices grow rapidly; resolutions above 24 use substantially more RAM.
"""
import argparse
import numpy as np
from regular_basis_experiment import B, WIDTH, X_CENTER, coefficients, evaluate
from regular_poisson_experiment import collocation, solve_dense


def solve_test(n):
    # Exact W=(G,0,0), where G is an axisymmetric Gaussian. Its vector
    # source is S=Delta W+(1/3) grad(div W). Decompose the solution as
    # Delta V=S, Delta chi=div V, W=V-(1/4) grad chi.
    # For THIS source: Vx=O(r^-3), Vy=y*O(r^-4), chi=O(r^-2).
    modes={'vx':collocation(n,0,3),'vh':collocation(n,1,4),'chi':collocation(n,0,2)}
    nodes,s,xi,eta,fxi0,_,fE0,_,_=modes['vx']
    x=B*xi*eta
    rho2=B*B*(xi*xi-1)*(1-eta*eta)
    dx=x-X_CENTER
    gaussian=np.exp(-WIDTH*(dx*dx+rho2))

    def solve(key,mode,source):
        _,_,_,_,fxi,fxixi,fE,fEE,corner=modes[key]
        h2=B*B*(xi*xi-eta*eta)
        operator=((xi*xi-1)[:,None]*fxixi+2*(mode+1)*xi[:,None]*fxi
                  +(1-eta*eta)[:,None]*fEE-2*(mode+1)*eta[:,None]*fE)/h2[:,None]
        solution,rank=solve_dense(operator,corner,source,row_equilibrate=True)
        if rank!=n*n-2:
            raise RuntimeError('Experimental matrix is numerically rank deficient for {} at n={}'.format(key,n))
        return solution

    source_x=(4*WIDTH**2*(dx*dx+rho2)-6*WIDTH+(4*WIDTH**2*dx*dx-2*WIDTH)/3)*gaussian
    source_h=4*WIDTH**2*dx*gaussian/3  # S_y=y*source_h, S_z=z*source_h.
    vx=solve('vx',0,source_x)
    vh=solve('vh',1,source_h)

    denominator=B*(xi*xi-eta*eta)
    vx_x=(eta*(xi*xi-1)*(fxi0@vx)+xi*(1-eta*eta)*(fE0@vx))/denominator
    fxi1=modes['vh'][4]
    fE1=modes['vh'][6]
    h=(1-s)**4*vh
    rho_h_rho=rho2*(xi*(fxi1@vh)-eta*(fE1@vh))/(B*denominator)
    chi=solve('chi',0,vx_x+2*h+rho_h_rho)
    coeff=[coefficients(nodes,solution.reshape(n,n)) for solution in (vx,vh,chi)]

    def sample(points):
        x,y,z=np.moveaxis(points,-1,0)
        rho=np.hypot(y,z)
        rplus=np.hypot(x-B,rho)
        rminus=np.hypot(x+B,rho)
        xi=(rplus+rminus)/(2*B)
        eta=(rminus-rplus)/(2*B)
        s=(xi-1)/(xi+1)
        fields,gradient_x,gradient_r_over_rho=[],[],[]
        for c,power in zip(coeff,(3,4,2)):
            g,gA,_,gE,_=evaluate(c,2*s-1,eta)
            pref=(1-s)**power
            f=pref*g
            fxi=(1-s)**2*(-.5*power*(1-s)**(power-1)*g+pref*gA)
            feta=pref*gE
            denominator=B*(xi*xi-eta*eta)
            fx=(eta*(xi*xi-1)*fxi+xi*(1-eta*eta)*feta)/denominator
            fr_over_rho=(xi*fxi-eta*feta)/(B*denominator)
            fields.append(f)
            gradient_x.append(fx)
            gradient_r_over_rho.append(fr_over_rho)
        transverse=fields[1]-.25*gradient_r_over_rho[2]
        return np.stack((fields[0]-.25*gradient_x[2],y*transverse,z*transverse),axis=-1)

    # Offset y and z by half a cell to avoid evaluating at the coordinate
    # axis; compare on the same Cartesian subdomain for all spectral grids.
    h=.125
    axis_x=np.arange(-3,-.999,h)
    axis_yz=np.arange(.0625,2.063,h)
    x,y,z=np.meshgrid(axis_x,axis_yz,axis_yz,indexing='ij')
    numerical=sample(np.stack((x,y,z),axis=-1))
    dx=x-X_CENTER
    gaussian=np.exp(-WIDTH*(dx*dx+y*y+z*z))
    exact=np.stack((gaussian,0*gaussian,0*gaussian),axis=-1)
    source=np.stack(((4*WIDTH**2*(dx*dx+y*y+z*z)-6*WIDTH
                      +(4*WIDTH**2*dx*dx-2*WIDTH)/3)*gaussian,
                     4*WIDTH**2*dx*y*gaussian/3,4*WIDTH**2*dx*z*gaussian/3),axis=-1)

    def first(a,axis):
        return (np.roll(a,2,axis)-8*np.roll(a,1,axis)+8*np.roll(a,-1,axis)-np.roll(a,-2,axis))/(12*h)
    def second(a,axis):
        return (-np.roll(a,2,axis)+16*np.roll(a,1,axis)-30*a
                +16*np.roll(a,-1,axis)-np.roll(a,-2,axis))/(12*h*h)
    def momentum(a):
        divergence=sum(first(a[...,i],i) for i in range(3))
        return np.stack([sum(second(a[...,i],j) for j in range(3))+first(divergence,i)/3
                         for i in range(3)],axis=-1)
    interior=(slice(4,-4),)*3  # Mixed derivatives require four boundary cells.
    def rms(a):
        return float(np.sqrt(np.mean(np.sum(a[interior]**2,axis=-1))))
    return rms(numerical-exact),rms(momentum(numerical)-source),rms(momentum(exact)-source)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--resolutions',type=int,nargs='+',default=[8,16,24])
    args=parser.parse_args()
    if len(args.resolutions)<2 or any(n<8 or n>32 for n in args.resolutions) or any(a>=b for a,b in zip(args.resolutions,args.resolutions[1:])):
        parser.error('provide increasing resolutions between 8 and 32; dense matrices are expensive')
    print('Artificial flat vector problem; independent 3D Cartesian finite-difference residuals.')
    results=[]
    for n in args.resolutions:
        values=solve_test(n)
        results.append(values)
        print('n={:2d} W error={:.3e} momentum residual={:.3e} exact-field FD floor={:.3e}'.format(n,*values),flush=True)
    if results[-1][2]>1e-5:
        raise AssertionError('The exact-field finite-difference check did not reach its expected accuracy')
    if not (results[-1][0]<results[0][0] and results[-1][1]<results[0][1]):
        raise AssertionError('The manufactured vector errors did not improve across these resolutions')
    print('Errors improved in this special flat case; the floor is not yet reached and physical binaries remain untested.')


if __name__=='__main__':
    main()
