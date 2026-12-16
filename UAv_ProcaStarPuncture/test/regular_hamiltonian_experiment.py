#!/usr/bin/env python3
"""Experimental nonlinear Hamiltonian solve on an analytic curved background.

This solves an artificial axisymmetric problem with q_ij=exp(2f) delta_ij
and a PRESCRIBED analytic longitudinal tensor. It does NOT solve the momentum
constraint, use the stellar table, contain a black hole, or produce physical
initial data. The background is conformally flat, not a general star metric.
Only NumPy is needed. OPENBLAS_NUM_THREADS=1 avoids oversubscription.
"""
import numpy as np
from regular_basis_experiment import B, coefficients, evaluate
from regular_poisson_experiment import collocation, solve_dense


def reference(x,rho):
    # psi=1+u, q_ij=e^(2f) delta_ij, W=(G,0,0).  The forcing is
    # analytic and manufactured; it is not a Proca stress tensor.
    r2=(x+1.3)**2+rho*rho
    u=.04*np.exp(-.2*r2)
    rf2=(x-.2)**2+rho*rho
    f=.08*np.exp(-.12*rf2)
    rw2=(x+1.5)**2+rho*rho
    G=.025*np.exp(-.3*rw2)
    ux=-.4*(x+1.3)*u
    ur=-.4*rho*u
    lapu=(.16*r2-1.2)*u
    fx=-.24*(x-.2)*f
    fr=-.24*rho*f
    lapf=(.0576*rf2-.72)*f
    curvature=np.exp(-2*f)*(-4*lapf-2*(fx*fx+fr*fr))
    gx=-.6*(x+1.5)*G
    gr=-.6*rho*G
    # (L_q W)^2 has the same contraction as the flat longitudinal tensor
    # for q=e^(2f) delta.
    a2=8*gx*gx/3+2*gr*gr
    source=(np.exp(-2*f)*(lapu+fx*ux+fr*ur)-curvature*(1+u)/8
            +a2/(8*(1+u)**7))
    return u,f,fx,fr,curvature,a2,source


def solve_test(n):
    nodes,s,xi,eta,fxi,fxixi,fE,fEE,corner=collocation(n,0)
    x=B*xi*eta
    rho2=B*B*(xi*xi-1)*(1-eta*eta)
    rho=np.sqrt(rho2)
    _,f,fx,fr,curvature,a2,source=reference(x,rho)
    denominator=B*(xi*xi-eta*eta)
    ux=(eta*(xi*xi-1))[:,None]*fxi/denominator[:,None]+(xi*(1-eta*eta))[:,None]*fE/denominator[:,None]
    ur_over_rho=(xi[:,None]*fxi-eta[:,None]*fE)/(B*denominator[:,None])
    lap=((xi*xi-1)[:,None]*fxixi+2*xi[:,None]*fxi
         +(1-eta*eta)[:,None]*fEE-2*eta[:,None]*fE)/(B*denominator[:,None])
    field_operator=np.diag(1-s)
    linear=(np.exp(-2*f)[:,None]*(lap+fx[:,None]*ux+(fr*rho)[:,None]*ur_over_rho)
            -curvature[:,None]*field_operator/8)

    def residual(solution):
        psi=1+(1-s)*solution
        if np.any(psi<=0): raise ValueError('Nonpositive conformal factor')
        return linear@solution-curvature/8+a2/(8*psi**7)-source
    def jacobian(solution):
        psi=1+(1-s)*solution
        return linear-(7*a2/(8*psi**8))[:,None]*field_operator

    solution=np.zeros(n*n)
    # Independent directional finite difference of the Newton Jacobian.
    direction=np.sin(np.arange(n*n)+.3)
    step=1e-6
    fd=(residual(solution+step*direction)-residual(solution-step*direction))/(2*step)
    action=jacobian(solution)@direction
    relative=float(np.linalg.norm(fd-action)/max(1.,np.linalg.norm(action)))
    if relative>1e-7: raise AssertionError('Manufactured Hamiltonian Jacobian check failed')
    for iteration in range(10):
        update,rank=solve_dense(jacobian(solution),corner,-residual(solution),row_equilibrate=True)
        if rank!=n*n-2: raise RuntimeError('Experimental matrix is numerically rank deficient')
        solution+=update
        if np.max(np.abs((1-s)*update))<1e-10: break
    else:
        raise RuntimeError('Experimental Newton iteration did not settle')
    corner_error=float(np.max(np.abs(corner@solution)))
    coeff=coefficients(nodes,solution.reshape(n,n))

    # Evaluate at the same off-axis 3D grid for every spectral resolution.
    h=.125
    axis_x=np.arange(-3,-.999,h)
    axis_yz=np.arange(.0625,2.063,h)
    x,y,z=np.meshgrid(axis_x,axis_yz,axis_yz,indexing='ij')
    rho=np.hypot(y,z)
    rplus=np.hypot(x-B,rho)
    rminus=np.hypot(x+B,rho)
    xi=(rplus+rminus)/(2*B)
    eta=(rminus-rplus)/(2*B)
    s=(xi-1)/(xi+1)
    g,*_=evaluate(coeff,2*s-1,eta)
    u=(1-s)*g
    exact,f,fx,fr,curvature,a2,source=reference(x,rho)

    def first(a,k):
        return (np.roll(a,2,k)-8*np.roll(a,1,k)+8*np.roll(a,-1,k)-np.roll(a,-2,k))/(12*h)
    def second(a,k):
        return (-np.roll(a,2,k)+16*np.roll(a,1,k)-30*a
                +16*np.roll(a,-1,k)-np.roll(a,-2,k))/(12*h*h)
    def constraint(v):
        psi=1+v
        return (np.exp(-2*f)*(sum(second(v,k) for k in range(3))
                +fx*first(v,0)+fr*y/rho*first(v,1)+fr*z/rho*first(v,2))
                -curvature*psi/8+a2/(8*psi**7)-source)
    interior=(slice(4,-4),)*3
    def rms(a): return float(np.sqrt(np.mean(a[interior]**2)))
    return rms(u-exact),rms(constraint(u)),rms(constraint(exact)),relative,corner_error


def main():
    print('Artificial nonlinear scalar problem on a nonconstant conformally flat background.')
    results=[]
    for n in (8,12,16,24):
        values=solve_test(n)
        results.append(values)
        print('n={:2d} u error={:.3e} H residual={:.3e} exact-field FD floor={:.3e} '
              'Jacobian error={:.3e} corner={:.3e}'.format(n,*values),flush=True)
    if not (results[-1][0]<results[0][0] and results[-1][1]<results[0][1] and results[-1][2]<1e-7):
        raise AssertionError('The artificial Hamiltonian check did not improve or its FD reference failed')
    print('Errors improved in this scalar test; the coupled star-puncture equations remain untested.')


if __name__=='__main__':
    main()
