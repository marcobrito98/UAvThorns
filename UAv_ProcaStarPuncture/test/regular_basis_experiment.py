#!/usr/bin/env python3
"""Prototype axis-regular spectral variables on smooth scalar functions.

This is a numerical experiment, NOT an elliptic solver or physical initial
data. It compares Laplacians at the SAME physical points of analytic scalar
functions represented in (1) the current TwoPunctures variables and (2) a
regularized Fourier-mode ansatz on different collocation nodes. It does not
handle the coupled constraints, a puncture, real stellar data, or general
nonconformal metrics. Only NumPy is needed.
"""
import argparse
import numpy as np
from numpy.polynomial import chebyshev as cheb

B = 2.0
WIDTH = .2
X_CENTER = -1.3


def coefficients(nodes, values):
    """Chebyshev interpolant on a tensor product of the supplied nodes."""
    n = len(nodes)-1
    return cheb.chebfit(nodes, cheb.chebfit(nodes, values, n).T, n).T


def evaluate(c, a, b):
    return [cheb.chebval2d(a, b, cheb.chebder(c, order, axis=axis))
            if order else cheb.chebval2d(a, b, c)
            for axis,order in ((0,0),(0,1),(0,2),(1,1),(1,2))]


def analytic_cartesian(x, y, z, m):
    r2=(x-X_CENTER)**2+y*y+z*z
    gaussian=np.exp(-WIDTH*r2)
    prefactor=np.real((y+1j*z)**m)
    lapf=(4*WIDTH**2*r2-6*WIDTH)*gaussian
    return prefactor*gaussian, prefactor*(lapf-4*m*WIDTH*gaussian)


def check_analytic_laplacian():
    # Independent fourth-order Cartesian differences at two off-axis points.
    points=np.array([[-1.9,.13,.21],[.4,.37,-.24]])
    h=1e-3
    for m in range(4):
        value,exact=analytic_cartesian(*points.T,m)
        fd=np.zeros(len(points))
        for axis in range(3):
            e=np.eye(3)[axis]*h
            sample=lambda offset: analytic_cartesian(*(points+offset*e).T,m)[0]
            fd+=(-sample(2)+16*sample(1)-30*value+16*sample(-1)-sample(-2))/(12*h*h)
        if np.max(np.abs(fd-exact))>1e-8:
            raise AssertionError('Analytic Cartesian Laplacian check failed for m={}'.format(m))


def focus_regularize(c, mode):
    """Impose the leading smoothness condition at both focal corners.

    At xi=1, eta=+/-1 a smooth Cartesian profile requires
    f_xi = +/- f_eta.  On the compactified coordinate used below,
    f_xi = f_A at A=-1.  The correction vanishes at A=+/-1 and adjusts
    f_A independently at both corners.  Further regularity and a
    puncture-compatible solver still need to be established.
    """
    c=c.copy()
    # This profile has unit A derivative at A=-1 and decays fast enough
    # that rho**mode*f still tends to zero at infinity.
    A=cheb.Chebyshev([0.,1.])
    profile=((A+1)*((1-A)/2)**(mode+1)).coef
    if len(profile)>c.shape[0]:
        raise ValueError('Resolution too low for the requested mode')
    for sign in (-1,1):
        fA=cheb.chebval2d(-1.,float(sign),cheb.chebder(c,1,axis=0))
        fB=cheb.chebval2d(-1.,float(sign),cheb.chebder(c,1,axis=1))
        correction=sign*fB-fA
        c[:len(profile),:2]+=correction*np.outer(profile,np.array([.5,.5*sign]))
    return c


def run(n, x, rho):
    nodes=-np.cos(np.pi*(np.arange(n)+.5)/n)
    A,eta=np.meshgrid(nodes,nodes,indexing='ij')

    # Prototype: xi=(1+s)/(1-s), eta=cos(R), s=(A+1)/2.  Write a
    # Fourier mode as rho**m*cos(m*phi)*f(xi,eta), and differentiate
    # using the analytic cancellation of the singular m**2/rho**2 terms.
    s=(A+1)/2
    xi=(1+s)/(1-s)
    r2=B*B*(xi*xi-1)*(1-eta*eta)
    xpos=B*xi*eta
    f=np.exp(-WIDTH*((xpos-X_CENTER)**2+r2))
    new_coeff=coefficients(nodes,f)

    # Existing TwoPunctures: A=-cos(alpha), B=-cos(beta), and the
    # physical unknown is (A-1)*v.  Since the analytic functions contain
    # exactly one Fourier mode, fitting that mode in two dimensions is
    # equivalent to the corresponding Fourier interpolation here.
    B_old=eta
    X=2*np.arctanh((A+1)/2)
    R=np.pi/2+2*np.arctan(B_old)
    x_old=B*np.cosh(X)*np.cos(R)
    rho_old=B*np.sinh(X)*np.sin(R)
    f_old=np.exp(-WIDTH*((x_old-X_CENTER)**2+rho_old*rho_old))

    # Evaluate both interpolants at identical Cartesian points, phi=0.
    rplus=np.hypot(x-B,rho)
    rminus=np.hypot(x+B,rho)
    xi=(rplus+rminus)/(2*B)
    eta=(rminus-rplus)/(2*B)
    s=(xi-1)/(xi+1)
    A_old=2*np.sqrt(s)-1
    R=np.arccos(eta)
    B_old=np.tan(R/2-np.pi/4)
    ds=(1-s)**2/2
    d2s=-(1-s)**3/2
    h2=B*B*(xi*xi-eta*eta)
    X=2*np.arctanh((A_old+1)/2)
    AX=1-((A_old+1)/2)**2
    BR=(1+B_old*B_old)/2

    out={}
    for m in range(4):
        _,fA,fAA,feta,fetaeta=evaluate(focus_regularize(new_coeff,m),2*s-1,eta)
        fxi=2*fA*ds
        fxixi=4*fAA*ds*ds+2*fA*d2s
        _,truth=analytic_cartesian(x,rho,0*rho,m)
        regular=(rho**m*((xi*xi-1)*fxixi+2*(m+1)*xi*fxi
                 +(1-eta*eta)*fetaeta-2*(m+1)*eta*feta)/h2)
        old_coeff=coefficients(nodes,rho_old**m*f_old/(A-1))
        v,vA,vAA,vB,vBB=evaluate(old_coeff,A_old,B_old)
        ux=AX*(v+(A_old-1)*vA)
        ur=BR*(A_old-1)*vB
        uxx=AX*AX*(2*vA+(A_old-1)*vAA)-((A_old+1)/2)*AX*(v+(A_old-1)*vA)
        urr=BR*BR*(A_old-1)*vBB+B_old*BR*(A_old-1)*vB
        old=(uxx+urr+ux/np.tanh(X)+ur/np.tan(R))/h2-m*m*(A_old-1)*v/(rho*rho)
        out[m]=(np.sqrt(np.mean((old-truth)**2,axis=0)),
                np.sqrt(np.mean((regular-truth)**2,axis=0)))
    return out


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--resolutions',type=int,nargs='+',default=[12,24,48])
    args=parser.parse_args()
    if len(args.resolutions)<2 or any(n<8 for n in args.resolutions) or any(a>=b for a,b in zip(args.resolutions,args.resolutions[1:])):
        parser.error('provide at least two strictly increasing resolutions >= 8')
    check_analytic_laplacian()
    x,rho=np.meshgrid(np.array([-2.1,-2.,-1.9,-1.,0.,1.9]),
                      np.array([.1,.01,.001,.0001]),indexing='ij')
    print('Analytic single-mode Gaussians; Laplacian RMS at the same six x positions per radius.')
    print('The representations use different collocation points; this is not a constraint solve.')
    results=[]
    for n in args.resolutions:
        result=run(n,x,rho)
        results.append(result)
        for m,(old,regular) in result.items():
            print('n={:2d} m={} old={} regular={}'.format(
                  n,m,np.array2string(old,precision=3),np.array2string(regular,precision=3)))
    for m in range(4):
        if np.any(results[-1][m][1]>=results[0][m][1]):
            raise AssertionError('Prototype did not improve with resolution for m={}'.format(m))
    print('Regular prototype errors decreased for these functions; further regularity and the coupled solve remain untested.')


if __name__=='__main__':
    main()
