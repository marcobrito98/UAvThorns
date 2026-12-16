#!/usr/bin/env python3
"""Exercise the actual coupled spectral solver with known smooth solutions.

This test uses artificial forcing, not physical Proca data. It requires a
Cactus executable built with the modified TwoPunctures and UAv thorn, and NumPy.
For each resolution it compares the off-collocation Cartesian reconstruction
of psi, W and (LW)^ij with independent analytic functions.  It also compares
constraint residuals with the known manufactured forcing.  The optional oracle
run interpolates exact (LW)^ij at the collocation points, isolating tensor
interpolation from errors in differentiating the numerical W.  Output labels
"A" refer to the conformal longitudinal tensor, which is the entire
trace-free curvature in these artificial cases.
"""
import argparse
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np

THORN = Path(__file__).resolve().parents[1]
P = np.array([.025, -.03, .02])
CENTER_U = np.array([-1.3, .2, -.1])
CENTER_W = np.array([-1.5, .3, -.2])
CENTER_F = np.array([.2, -.1, .15])


def replace(par, name, value):
    par, count = re.subn(r'(?m)^\s*' + re.escape(name) + r'\s*=.*$', f'{name} = {value}', par)
    if count != 1:
        raise ValueError(f'Expected exactly one {name}, found {count}')
    return par


def analytic(x, curved):
    """Independent Cartesian reference and explicit manufactured forcing."""
    duvec = x - CENTER_U
    dwvec = x - CENTER_W
    dfvec = x - CENTER_F
    ru2 = np.sum(duvec*duvec, axis=-1)
    rw2 = np.sum(dwvec*dwvec, axis=-1)
    rf2 = np.sum(dfvec*dfvec, axis=-1)
    u = .04*np.exp(-.2*ru2)
    G = np.exp(-.3*rw2)
    f = (.08 if curved else 0)*np.exp(-.12*rf2)
    psi = 1+u
    gradu = -.4*duvec*u[..., None]
    lapu = (.16*ru2-1.2)*u
    gradf = -.24*dfvec*f[..., None]
    lapf = (.0576*rf2-.72)*f
    gradG = -.6*dwvec*G[..., None]
    lapG = (.36*rw2-1.8)*G
    eye = np.eye(3)
    hessG = (.36*dwvec[..., :, None]*dwvec[..., None, :]- .6*eye)*G[..., None, None]
    flat_lw = (gradG[..., :, None]*P + gradG[..., None, :]*P[:, None]
               - (2/3)*np.sum(gradG*P, axis=-1)[..., None, None]*eye)
    invq = np.exp(-2*f)
    curvature = invq*(-4*lapf-2*np.sum(gradf*gradf, axis=-1))
    forcing_h = (invq*(lapu+np.sum(gradf*gradu, axis=-1))-curvature*psi/8
                 + np.sum(flat_lw*flat_lw, axis=(-2,-1))/(8*psi**7))
    forcing_m = invq[..., None]*(P*lapG[..., None]
                + np.einsum('...ij,j->...i', hessG, P)/3
                + 3*np.einsum('...ij,...j->...i', flat_lw, gradf))
    return psi, P*G[..., None], invq[..., None, None]*flat_lw, f, gradf, curvature, forcing_h, forcing_m


def load_grid(output):
    arrays = [np.loadtxt(output/name, comments='#', ndmin=2) for name in
              ('admbase-metric.xyz.asc','admbase-curv.xyz.asc','twopunctures-curved_w.xyz.asc')]
    a = arrays[0]
    for other in arrays[1:]:
        if a.shape[0] != other.shape[0] or not np.allclose(a[:,9:12],other[:,9:12],rtol=0,atol=1e-10):
            raise ValueError('Metric, curvature, and W grids do not match')
    if len(set(map(tuple,a[:,[0,2,4]]))) != 1:
        raise ValueError('Expected one iteration and one refinement level')
    xyz = a[:,9:12]
    axes = [np.unique(xyz[:,i]) for i in range(3)]
    nx,ny,nz = map(len,axes)
    if len(xyz) != nx*ny*nz:
        raise ValueError('Grid is incomplete or contains duplicate points')
    order = np.lexsort((xyz[:,0],xyz[:,1],xyz[:,2]))
    z,y,x = np.meshgrid(axes[2],axes[1],axes[0],indexing='ij')
    expected = np.stack((x,y,z),axis=-1)
    if not np.allclose(xyz[order],expected.reshape(-1,3),rtol=0,atol=1e-10):
        raise ValueError('Unexpected Cartesian grid layout')
    spacing = np.diff(axes[0])
    if not len(spacing) or not np.allclose(spacing,spacing[0],rtol=1e-10,atol=1e-10):
        raise ValueError('Grid is not uniform')
    for axis in axes[1:]:
        if not np.allclose(np.diff(axis),spacing[0],rtol=1e-10,atol=1e-10):
            raise ValueError('This diagnostic expects the same spacing in all directions')
    shape = (nz,ny,nx)
    return expected, spacing[0], [item[order,12:].reshape(shape+(-1,)) for item in arrays]


def deriv(a, physical_axis, h):
    axis = 2-physical_axis  # stored as z,y,x
    return (np.roll(a,2,axis)-8*np.roll(a,1,axis)+8*np.roll(a,-1,axis)-np.roll(a,-2,axis))/(12*h)


def second(a, physical_axis, h):
    axis = 2-physical_axis
    return (-np.roll(a,2,axis)+16*np.roll(a,1,axis)-30*a
            +16*np.roll(a,-1,axis)-np.roll(a,-2,axis))/(12*h*h)


def scalar_rms(values, mask):
    return float(np.sqrt(np.mean(np.asarray(values)[mask]**2)))


def vector_rms(values, mask):
    return float(np.sqrt(np.mean(np.sum(np.asarray(values)[mask]**2,axis=-1))))


def tensor_rms(values, mask):
    return float(np.sqrt(np.mean(np.sum(np.asarray(values)[mask]**2,axis=(-2,-1)))))


def matrix(six):
    result=np.zeros(six.shape[:-1]+(3,3))
    for column,(i,j) in enumerate(((0,0),(0,1),(0,2),(1,1),(1,2),(2,2))):
        result[...,i,j]=result[...,j,i]=six[...,column]
    return result


def equations(psi, A, f, gradf, R, h):
    """Independent 4th-order Cartesian constraints for q=e^(2f) delta."""
    lap=sum(second(psi,i,h) for i in range(3))
    grad=np.stack([deriv(psi,i,h) for i in range(3)],axis=-1)
    a2=np.exp(4*f)*np.sum(A*A,axis=(-2,-1))
    H=np.exp(-2*f)*(lap+np.sum(gradf*grad,axis=-1))-R*psi/8+a2/(8*psi**7)
    M=np.zeros(psi.shape+(3,))
    for i in range(3):
        for j in range(3):
            M[...,i]+=deriv(A[...,i,j],j,h)+5*gradf[...,j]*A[...,i,j]
    return H,M


def measure(output,curved,half_width):
    xyz,h,(metric,curv,w)=load_grid(output)
    psi_ref,w_ref,A_ref,f,gradf,R,H_source,M_source=analytic(xyz,curved)
    q=np.exp(2*f)
    if not np.allclose(metric[...,1],0,rtol=0,atol=1e-12) or not np.allclose(metric[...,2],0,rtol=0,atol=1e-12) or not np.allclose(metric[...,4],0,rtol=0,atol=1e-12):
        raise ValueError('Manufactured conformal metric has unexpected off-diagonal components')
    if np.any(metric[...,0]<=0): raise ValueError('Nonpositive metric component')
    psi=(metric[...,0]/q)**.25
    K=matrix(curv)
    A=psi[...,None,None]**2*np.exp(-4*f)[...,None,None]*K
    dw=np.stack([deriv(w,i,h) for i in range(3)],axis=-2)
    trace=np.trace(dw,axis1=-2,axis2=-1)
    A_from_w=np.exp(-2*f)[...,None,None]*(dw+np.swapaxes(dw,-1,-2)-(2/3)*trace[...,None,None]*np.eye(3))
    # Four grid cells are needed because the momentum residual of A_from_w
    # differentiates W twice.  No physical puncture is present in this test.
    extent=min(2.5,half_width-4*h)
    if extent<=0: raise ValueError('Domain is too small for the 4th-order diagnostic')
    interior=np.max(np.abs(xyz),axis=-1)<=extent+1e-10
    axis=interior&(np.hypot(xyz[...,1],xyz[...,2])<1e-10)
    offaxis=interior&(np.hypot(xyz[...,1],xyz[...,2])>=.5)
    focus=interior&(np.linalg.norm(xyz-[-2,0,0],axis=-1)<.5)
    if not all(np.any(m) for m in (interior,axis,offaxis,focus)):
        raise ValueError('Comparison masks are empty; choose a finer grid or larger domain')
    H,M=equations(psi,A,f,gradf,R,h)
    Hr,Mr=equations(psi_ref,A_ref,f,gradf,R,h)
    Hw,Mw=equations(psi,A_from_w,f,gradf,R,h)
    values={
        'psi_error':scalar_rms(psi-psi_ref,interior),
        'W_error':vector_rms(w-w_ref,interior),
        'A_error':tensor_rms(A-A_ref,interior),
        'A_from_W_error':tensor_rms(A_from_w-A_ref,interior),
        'A_axis_error':tensor_rms(A-A_ref,axis),
        'A_focus_error':tensor_rms(A-A_ref,focus),
        'A_offaxis_error':tensor_rms(A-A_ref,offaxis),
        'H_residual':scalar_rms(H-H_source,interior),
        'M_residual':vector_rms(M-M_source,interior),
        'H_exact_fd_floor':scalar_rms(Hr-H_source,interior),
        'M_exact_fd_floor':vector_rms(Mr-M_source,interior),
        'H_from_W_residual':scalar_rms(Hw-H_source,interior),
        'M_from_W_residual':vector_rms(Mw-M_source,interior),
    }
    if not all(math.isfinite(v) for v in values.values()):raise ValueError('Non-finite diagnostic')
    return values


def prepare(template, output, mode, n, h, half_width, oracle):
    par=template
    for a in 'xyz':
        par=replace(par,'CoordBase::'+a+'min',-half_width)
        par=replace(par,'CoordBase::'+a+'max',half_width)
        par=replace(par,'CoordBase::d'+a,h)
    phi=max(8,2*((n+2)//3))
    for key,value in [('TwoPunctures::center_offset[0]',0),('TwoPunctures::par_m_plus',0),
                      ('TwoPunctures::par_P_plus[1]',0),('TwoPunctures::par_S_plus[2]',0),
                      ('UAv_ProcaStarPuncture::boost_velocity[1]',0),('TwoPunctures::npoints_A',n),
                      ('TwoPunctures::npoints_B',n),('TwoPunctures::npoints_phi',phi),
                      ('TwoPunctures::Newton_tol','1e-10'),('TwoPunctures::Newton_maxit',20),
                      ('UAv_ProcaStarPuncture::star_file','""'),('Cactus::cctk_itlast',0),
                      ('IOHDF5::out1D_every',0),('IOHDF5::out2D_every',0),('IOASCII::out0D_every',0),
                      ('IOScalar::outScalar_every',0),('IO::out_dir',f'"{output}"')]:
        par=replace(par,key,value)
    par+='\nTwoPunctures::use_uav_curved_background = yes\nTwoPunctures::check_curved_jacobian = yes\n'
    par+='TwoPunctures::keep_curved_w = yes\n'
    par+=f'UAv_ProcaStarPuncture::manufactured_test_case = "{mode}"\n'
    if oracle:par+='UAv_ProcaStarPuncture::manufactured_exact_longitudinal = yes\n'
    par+='IOASCII::out3D_every = 1\nIOASCII::output_ghost_points = no\n'
    par+='IOASCII::out3D_vars = "ADMBase::metric ADMBase::curv TwoPunctures::curved_W"\n'
    return par,phi


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable',type=Path,required=True)
    parser.add_argument('--work-root',type=Path,default=Path(tempfile.gettempdir()))
    parser.add_argument('--resolutions',type=int,nargs='+',default=[8,12,16])
    parser.add_argument('--spacing',type=float,default=.25)
    parser.add_argument('--half-width',type=float,default=3)
    parser.add_argument('--threads',type=int,default=1)
    parser.add_argument('--skip-oracle',action='store_true',help='Skip the exact-longitudinal reconstruction runs')
    args=parser.parse_args()
    exe=args.executable.resolve()
    if not exe.is_file() or not os.access(exe,os.X_OK):parser.error('executable must exist and be executable')
    if args.threads<1 or args.spacing<=0 or args.half_width<=4*args.spacing:
        parser.error('invalid threads, spacing, or domain size')
    if len(args.resolutions)<2 or any(n<4 for n in args.resolutions) or any(a>=b for a,b in zip(args.resolutions,args.resolutions[1:])):
        parser.error('provide at least two strictly increasing spectral resolutions >= 4')
    if not math.isclose(2*args.half_width/args.spacing,round(2*args.half_width/args.spacing),rel_tol=0,abs_tol=1e-9):parser.error('domain width must be divisible by spacing')
    args.work_root.mkdir(parents=True,exist_ok=True)
    run=Path(tempfile.mkdtemp(prefix='manufactured-spectral-',dir=args.work_root)).resolve()
    print('Artificial sources: these runs do not produce physical initial data.')
    print('Output:',run,flush=True)
    template=(THORN/'par/proca_star_puncture_boost.par').read_text()
    environment=dict(os.environ,OMP_NUM_THREADS=str(args.threads))
    all_results={}
    for mode in ('flat','conformal'):
        results=[]
        for n in args.resolutions:
            name=f'{mode}_{n}'
            par,phi=prepare(template,run/name,mode,n,args.spacing,args.half_width,False)
            parfile=run/(name+'.par');parfile.write_text(par);log=run/(name+'.log')
            print('Running',name,'spectral',n,n,phi,flush=True)
            with log.open('w') as stream:
                process=subprocess.run([str(exe),str(parfile)],cwd=run,env=environment,stdout=stream,stderr=subprocess.STDOUT)
            if process.returncode:raise RuntimeError(f'{name} failed ({process.returncode}); see {log}')
            text=log.read_text()
            if ('MANUFACTURED TEST' not in text or 'Manufactured collocation errors:' not in text
                or 'Unweighted spectral-point equation maxima:' not in text):
                raise RuntimeError(f'{name}: manufactured diagnostics missing; rebuild the executable and inspect {log}')
            match=re.search(r'relative W\s+([^,\s]+), dW\s+([^,\s]+), LW\s+([^;\s]+); focus max LW\s+([^\s]+)',text)
            if not match:raise RuntimeError(f'{name}: cannot parse collocation errors; see {log}')
            row=measure(run/name,mode=='conformal',args.half_width);row['n']=n;row['phi']=phi
            row['collocation_W_relative'],row['collocation_dW_relative'],row['collocation_LW_relative'],row['collocation_focus_max']=map(float,match.groups())
            results.append(row)
            print('  psi error={psi_error:.3e}, W error={W_error:.3e}, A error={A_error:.3e}, '
                  'A from W={A_from_W_error:.3e}, H residual={H_residual:.3e}, M residual={M_residual:.3e}'.format(**row),flush=True)
            print('  relative collocation W={collocation_W_relative:.3e}, dW={collocation_dW_relative:.3e}, '
                  'LW={collocation_LW_relative:.3e}, focus max LW error={collocation_focus_max:.3e}; '
                  'M residual from grid W={M_from_W_residual:.3e}'.format(**row),flush=True)
            print('  A error axis={A_axis_error:.3e}, focus={A_focus_error:.3e}, off-axis={A_offaxis_error:.3e}; '
                  'exact-field FD floors H={H_exact_fd_floor:.3e}, M={M_exact_fd_floor:.3e}'.format(**row),flush=True)
        all_results[mode]=results
        for key in ('psi_error','W_error','A_error','H_residual','M_residual'):
            if results[-1][key]>=results[0][key]:
                raise AssertionError(f'{mode}: {key} did not improve from lowest to highest spectral resolution')
        if not args.skip_oracle:
            n=args.resolutions[-1];name=f'{mode}_{n}_exact_lw'
            par,phi=prepare(template,run/name,mode,n,args.spacing,args.half_width,True)
            parfile=run/(name+'.par');parfile.write_text(par);log=run/(name+'.log')
            print('Running reconstruction oracle',name,flush=True)
            with log.open('w') as stream:
                process=subprocess.run([str(exe),str(parfile)],cwd=run,env=environment,stdout=stream,stderr=subprocess.STDOUT)
            if process.returncode:raise RuntimeError(f'{name} failed ({process.returncode}); see {log}')
            oracle=measure(run/name,mode=='conformal',args.half_width);all_results[mode+'_exact_lw']=oracle
            print('  exact-LW interpolation A error={A_error:.3e}, axis={A_axis_error:.3e}, '
                  'focus={A_focus_error:.3e}, off-axis={A_offaxis_error:.3e}'.format(**oracle),flush=True)
    import json
    (run/'summary.json').write_text(json.dumps(all_results,indent=2)+'\n')
    print('Manufactured errors decreased; this does not establish physical binary convergence.')
    print('Inspect axis/focus errors, off-grid residuals, and the exact-field FD floor in',run)

if __name__=='__main__':main()
