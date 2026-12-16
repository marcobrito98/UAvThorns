#!/usr/bin/env python3
"""Small real-table integration smoke test for the curved Proca-star solver.

Example: python3 test/curved_solver_test.py --star-data /path/to/0.82.dat \\
    --executable /path/to/Cactus/exe/cactus_ET
The small single-grid runs are not a production or convergence test.
"""
import argparse
import ctypes as c
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import numpy as np

THORN = Path(__file__).resolve().parents[1]
D3 = c.c_double * 3
D2 = D3 * 2
M3 = D3 * 3

class Table(c.Structure):
    _fields_ = [('nr',c.c_size_t),('nt',c.c_size_t),('dx',c.c_double),('dt',c.c_double),('values',c.POINTER(c.c_double))]
class Parameters(c.Structure):
    _fields_ = [('center',D3),('axis',D3),('compactification',c.c_double),('mu',c.c_double),('omega',c.c_double),('field_scale',c.c_double)]
class Fields(c.Structure):
    _fields_ = [('a',D2),('ebar',D2),('bbar',D2),('phibar',c.c_double*2)]
class Geometry(c.Structure):
    _fields_ = [('metric',M3),('inverse_metric',M3),('extrinsic_curvature',M3),('sqrt_gamma',c.c_double),('lapse',c.c_double),('shift',D3),('trace_k',c.c_double)]

def replace(par, name, value):
    par, count = re.subn(r'(?m)^\s*'+re.escape(name)+r'\s*=.*$', f'{name} = {value}', par)
    if count != 1:
        raise ValueError(f'Expected exactly one {name} assignment, found {count}')
    return par

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--star-data',type=Path,required=True)
    parser.add_argument('--executable',type=Path,required=True)
    parser.add_argument('--work-root',type=Path,default=Path(tempfile.gettempdir()))
    parser.add_argument('--threads',type=int,default=1)
    parser.add_argument('--taper',choices=('compact','smooth'),default='compact',
                        help='Curved-background free-data taper (default: compact)')
    args=parser.parse_args()
    star, exe = args.star_data.resolve(), args.executable.resolve()
    if not star.is_file() or not exe.is_file() or not os.access(exe,os.X_OK):
        parser.error('star data and executable must exist; executable must be executable')
    if args.threads<1: parser.error('--threads must be positive')
    if args.threads>1:
        print('Warning: some LeanBSSNMoL versions have a threaded constraint-diagnostic race; '
              'use --threads 1 for reliable Lean constraint checks.',file=sys.stderr,flush=True)
    args.work_root.mkdir(parents=True,exist_ok=True)
    run=Path(tempfile.mkdtemp(prefix='curved-proca-test-',dir=args.work_root)).resolve()
    print('Test output:',run,flush=True)
    print('Curved-background taper:',args.taper,flush=True)
    libpath=run/'star_data.so'
    subprocess.run(['gcc','-std=c99','-O2','-shared','-fPIC',str(THORN/'src/star_data.c'),'-lm','-o',str(libpath)],check=True)
    lib=c.CDLL(str(libpath)); table=Table(); error=c.create_string_buffer(256)
    lib.ps_load.argtypes=[c.POINTER(Table),c.c_char_p,c.c_char_p,c.c_size_t]
    if lib.ps_load(c.byref(table),os.fsencode(star),error,len(error)):
        raise RuntimeError(error.value.decode())
    lib.ps_free.argtypes=[c.POINTER(Table)]
    lib.ps_evaluate_boost_geometry.argtypes=[c.POINTER(Table),c.POINTER(Parameters),c.POINTER(c.c_double),c.POINTER(c.c_double),c.c_double,c.POINTER(Geometry)]
    lib.ps_evaluate_boosted.argtypes=[c.POINTER(Table),c.POINTER(Parameters),c.POINTER(c.c_double),c.POINTER(c.c_double),c.POINTER(Fields)]
    params=Parameters(D3(-2,0,0),D3(2**-.5,0,2**-.5),1,1.5702,.82,1)
    template=(THORN/'par/proca_star_puncture_boost.par').read_text()
    for axis in 'xyz':
        template=replace(template,f'CoordBase::{axis}min',-4)
        template=replace(template,f'CoordBase::{axis}max',4)
        template=replace(template,f'CoordBase::d{axis}',.5)
    for key,value in [('TwoPunctures::npoints_A',12),('TwoPunctures::npoints_B',12),('TwoPunctures::npoints_phi',8),
                      ('Cactus::cctk_itlast',0),('IOHDF5::out1D_every',0),('IOHDF5::out2D_every',0)]:
        template=replace(template,key,value)
    template=replace(template,'UAv_ProcaStarPuncture::star_file',f'"{star}"')
    if '"' in str(star) or '\n' in str(star): raise ValueError('star-data path cannot be quoted safely in a par file')
    template+='\nTwoPunctures::use_uav_curved_background = yes\nTwoPunctures::check_curved_jacobian = yes\nUAv_ProcaStarPuncture::use_seed_gauge = yes\n'
    template+=f'UAv_ProcaStarPuncture::curved_taper_profile = "{args.taper}"\n'
    template+='IOASCII::out3D_every = 1\nIOASCII::output_ghost_points = no\n'
    template+='IOASCII::out3D_vars = "ADMBase::metric ADMBase::curv ADMBase::lapse ADMBase::shift LeanBSSNMoL::ham LeanBSSNMoL::mom ComplexProcaBase::A1i ComplexProcaBase::A2i ComplexProcaBase::E1i ComplexProcaBase::E2i ComplexProcaBase::Aphi1 ComplexProcaBase::Aphi2"\n'
    environment=dict(os.environ,OMP_NUM_THREADS=str(args.threads))
    try:
        cases = [('static_star',0,0,0,0,False),
                 ('boosted_star',0,0,0,-.08,False),
                 ('boosted_star_swap',0,0,0,-.08,True),
                 ('binary',.5,.05,.05,-.08,False),
                 ('binary_swap',.5,.05,.05,-.08,True),
                 ('binary_fine_axis',.5,.05,.05,-.08,False),
                 ('binary_focus',.5,.05,.05,-.08,False),
                 ('binary_focus_fine',.5,.05,.05,-.08,False)]
        binary_grid=None
        focus_curvature=None
        focus_jump=None
        for name,mass,momentum,spin,velocity,swap in cases:
            par=template
            if name=='binary_fine_axis':
                for axis in 'xyz': par=replace(par,f'CoordBase::d{axis}',.25)
            if name in ('binary_focus','binary_focus_fine'):
                h=.125 if name=='binary_focus' else .0625
                for axis,lower,upper in [('x',-2.5,-1.25),('y',-.5,.5),('z',-.5,.5)]:
                    par=replace(par,f'CoordBase::{axis}min',lower)
                    par=replace(par,f'CoordBase::{axis}max',upper)
                    par=replace(par,f'CoordBase::d{axis}',h)
                par=replace(par,'IOASCII::out0D_every',0)
                par=replace(par,'IOScalar::outScalar_every',0)
                par=replace(par,'IOASCII::out3D_vars','"ADMBase::metric ADMBase::curv"')
            if swap:
                par+='TwoPunctures::swap_xz = yes\n'
            for key,value in [('TwoPunctures::par_m_plus',mass),('TwoPunctures::par_P_plus[1]',momentum),
                              ('TwoPunctures::par_S_plus[2]',spin),('UAv_ProcaStarPuncture::boost_velocity[1]',velocity)]:
                par=replace(par,key,value)
            par=replace(par,'IO::out_dir',f'"{run/name}"')
            parfile=run/(name+'.par'); parfile.write_text(par); log=run/(name+'.log')
            print('Running',name,flush=True)
            with log.open('w') as stream:
                result=subprocess.run([str(exe),str(parfile)],cwd=run,env=environment,stdout=stream,stderr=subprocess.STDOUT)
            if result.returncode: raise RuntimeError(f'{name} failed ({result.returncode}); see {log}')
            log_text=log.read_text()
            if 'Curved spectral Jacobian finite-difference relative error:' not in log_text:
                raise RuntimeError(f'{name}: Jacobian check did not run; see {log}')
            spread=re.search(r'Curved spectral axis sampled azimuthal spread: \|u\|\s+([^,\s]+), \|LW\|\s+([^;\s]+)',log_text)
            if not spread or not all(np.isfinite(float(value)) for value in spread.groups()):
                raise RuntimeError(f'{name}: axis spectral regularity diagnostic missing or invalid; see {log}')
            output=run/name
            def load(filename): return np.loadtxt(output/filename,comments='#',ndmin=2)
            metric=load('admbase-metric.xyz.asc'); curvature=load('admbase-curv.xyz.asc')
            if not np.allclose(metric[:,9:12],curvature[:,9:12]): raise ValueError('Metric/curvature grid coordinates differ')
            if name in ('binary_focus','binary_focus_fine'):
                # The minus focus carries no puncture and must not contain a
                # spurious isolated spike in the reconstructed curvature.
                focus=np.array([-1.875,0,0])
                def at(point):
                    selected=np.flatnonzero(np.max(abs(curvature[:,9:12]-point),axis=1)<1e-10)
                    if len(selected)!=1: raise AssertionError(f'Expected one grid point at {point}')
                    return curvature[selected[0],12:]
                center=at(focus); neighbours=[]
                for i in range(3):
                    for sign in (-1,1):
                        offset=np.zeros(3); offset[i]=sign*h
                        neighbours.append(at(focus+offset))
                jump=float(np.max(abs(center-np.mean(neighbours,axis=0))))
                print(name,'empty-focus curvature jump',jump,flush=True)
                # This bound catches the observed O(1e-3--1e-2) focus spike;
                # it is a smoke-test bound, not a continuity/convergence proof.
                if not np.isfinite(jump) or jump>.001:
                    raise AssertionError(f'Spurious empty-focus curvature spike: {jump:g}')
                if focus_curvature is None:
                    focus_curvature=center
                    focus_jump=jump
                elif not np.allclose(center,focus_curvature,rtol=0,atol=1e-10):
                    raise AssertionError('Empty-focus curvature changes with evolution-grid spacing')
                elif jump>=focus_jump:
                    print('Focus continuity is not demonstrated: the measured jump did not decrease.',flush=True)
                continue
            if name=='binary':
                binary_grid=(metric,curvature)
            elif name=='binary_fine_axis':
                # The same spectral solution at the same Cartesian points
                # must not depend on the resolution of the evolution grid.
                # Restrict to the focal axis away from the puncture itself.
                for label,coarse,fine in zip(('metric','curvature'),binary_grid,(metric,curvature)):
                    def axis_points(a):
                        x=a[:,9:12]
                        mask=(abs(x[:,1])<1e-12)&(abs(x[:,2])<1e-12)&(x[:,0]>-2.5)&(x[:,0]<.5)
                        return {round(float(row[9]),10):row[12:] for row in a[mask]}
                    coarse_points,fine_points=axis_points(coarse),axis_points(fine)
                    common=sorted(coarse_points.keys()&fine_points.keys())
                    if not common: raise AssertionError('No common axis points for grid-consistency test')
                    diff=max(float(np.max(abs(coarse_points[x]-fine_points[x]))) for x in common)
                    print('binary axis grid consistency',label,'max difference',diff,flush=True)
                    if diff>1e-10: raise AssertionError(f'Axis {label} changes with grid spacing: {diff:g}')
            if mass==0:
                names=['a1i','a2i','e1i','e2i','aphi1','aphi2']
                columns=[load('complexprocabase-'+key+'.xyz.asc') for key in names]
                gauge=[load('admbase-lapse.xyz.asc'),load('admbase-shift.xyz.asc')]
                columns+=gauge
                for a in columns:
                    if not np.allclose(metric[:,9:12],a[:,9:12]): raise ValueError('Field grids differ')
                mask=np.max(abs(metric[:,9:12]-[-2,0,0]),axis=1)<1.01
                indices=np.flatnonzero(mask); errors=np.zeros(10); norms=np.zeros(10)
                for index in indices:
                    x=D3(*metric[index,9:12]); v=D3(0,velocity,0); geo=Geometry(); field=Fields()
                    if lib.ps_evaluate_boost_geometry(c.byref(table),c.byref(params),v,x,.002,c.byref(geo)) or lib.ps_evaluate_boosted(c.byref(table),c.byref(params),v,x,c.byref(field)):
                        raise RuntimeError('Cannot evaluate isolated seed')
                    ij=([0,0,0,1,1,2],[0,1,2,1,2,2])
                    expected=[np.array(geo.metric)[ij],np.array(geo.extrinsic_curvature)[ij],
                              np.array(field.a[0]),np.array(field.a[1]),np.array(field.ebar[0])/geo.sqrt_gamma,
                              np.array(field.ebar[1])/geo.sqrt_gamma,np.array([field.phibar[0]/geo.sqrt_gamma]),np.array([field.phibar[1]/geo.sqrt_gamma]),
                              np.array([geo.lapse]),np.array(geo.shift)]
                    actual=[metric[index,12:],curvature[index,12:]]+[a[index,12:] for a in columns]
                    for i,(a,b) in enumerate(zip(actual,expected)):
                        errors[i]+=np.sum((a-b)**2); norms[i]+=np.sum(b*b)
                relative=np.sqrt(errors/np.maximum(norms,1e-30))
                print(name,'relative errors metric,K,A1,A2,E1,E2,phi1,phi2,lapse,shift:',relative,flush=True)
                for i in range(10):
                    if norms[i]>1e-20 and relative[i]>.01: raise AssertionError(f'{name}: seed field {i} differs by {relative[i]:g}')
                    if norms[i]<=1e-20 and np.sqrt(errors[i]/len(indices))>1e-7: raise AssertionError(f'{name}: nonzero field {i}')
            else:
                for filename,limit in [('leanbssnmol-ham.xyz.asc',.02),('leanbssnmol-mom.xyz.asc',.005)]:
                    a=load(filename); x=a[:,9:12]
                    hole=np.array([.125,0,2]) if swap else np.array([2.125,0,0])
                    mask=(np.max(abs(x),axis=1)<3)&(np.sum((x-hole)**2,axis=1)>1.5**2)
                    values=a[mask,12:]; rms=np.sqrt(np.mean(np.sum(values*values,axis=1)))
                    print(name,filename,'masked RMS',rms,flush=True)
                    if not np.isfinite(rms) or rms>limit: raise AssertionError(f'{filename} RMS {rms:g} exceeds smoke-test limit {limit:g}')
        print('Curved Cactus integration smoke tests passed. Logs and output:',run)
        print('These smoke tests do not establish Hamiltonian or momentum convergence.')
    finally:
        lib.ps_free(c.byref(table))

if __name__=='__main__': main()
