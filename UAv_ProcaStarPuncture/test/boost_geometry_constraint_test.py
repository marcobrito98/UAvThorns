#!/usr/bin/env python3
"""Check boosted isolated-star constraints at two points using finite differences.

Usage: python3 test/boost_geometry_constraint_test.py /path/to/0.82.dat
This tests the seed, not a boosted black-hole binary solve.
"""
import ctypes as c, numpy as np
import subprocess, sys, tempfile
from pathlib import Path
if len(sys.argv) != 2:
 raise SystemExit(__doc__)
thorn=Path(__file__).resolve().parents[1]
tmp=tempfile.TemporaryDirectory(prefix='boost-geometry-')
libpath=Path(tmp.name)/'boosted.so'
subprocess.run(['gcc','-std=c99','-O2','-shared','-fPIC',str(thorn/'src/star_data.c'),'-lm','-o',str(libpath)],check=True)
D3=c.c_double*3; M3=D3*3; D2=D3*2
class T(c.Structure): _fields_=[('nr',c.c_size_t),('nt',c.c_size_t),('dx',c.c_double),('dt',c.c_double),('values',c.POINTER(c.c_double))]
class P(c.Structure): _fields_=[('center',D3),('axis',D3),('compactification',c.c_double),('mu',c.c_double),('omega',c.c_double),('field_scale',c.c_double)]
class F(c.Structure): _fields_=[('a',D2),('ebar',D2),('bbar',D2),('phibar',c.c_double*2)]
class G(c.Structure): _fields_=[('metric',M3),('inverse_metric',M3),('extrinsic_curvature',M3),('sqrt_gamma',c.c_double),('lapse',c.c_double),('shift',D3),('trace_k',c.c_double)]
l=c.CDLL(str(libpath)); tab=T(); e=c.create_string_buffer(256); assert l.ps_load(c.byref(tab),str(Path(sys.argv[1])).encode(),e,256)==0,e.value
l.ps_evaluate_boost_geometry.argtypes=[c.POINTER(T),c.POINTER(P),c.POINTER(c.c_double),c.POINTER(c.c_double),c.c_double,c.POINTER(G)]
l.ps_evaluate_boosted.argtypes=[c.POINTER(T),c.POINTER(P),c.POINTER(c.c_double),c.POINTER(c.c_double),c.POINTER(F)]
p=P(D3(0,0,0),D3(0,0,1),1,1.5702,.82,1); v=D3(.04,-.08,.03)
def evaluate(x,h0=.002):
 g=G(); assert l.ps_evaluate_boost_geometry(c.byref(tab),c.byref(p),v,D3(*x),h0,c.byref(g))==0
 return g
def conn(x,h):
 g=evaluate(x); inv=np.array(g.inverse_metric); dg=[]
 for i in range(3):
  d=np.zeros(3);d[i]=h; dg.append((np.array(evaluate(x+d).metric)-np.array(evaluate(x-d).metric))/(2*h))
 dg=np.array(dg); return np.einsum('kl,ijl->kij',inv,dg+dg.transpose(1,0,2)-dg.transpose(1,2,0))/2

def calc(x,h):
 g=evaluate(x); met=np.array(g.metric); inv=np.array(g.inverse_metric); K=np.array(g.extrinsic_curvature); gam=conn(x,h); dgam=[]; dK=[]; dk=[]
 for i in range(3):
  d=np.zeros(3);d[i]=h; gp=evaluate(x+d);gm=evaluate(x-d)
  dgam.append((conn(x+d,h)-conn(x-d,h))/(2*h)); dK.append((np.array(gp.extrinsic_curvature)-np.array(gm.extrinsic_curvature))/(2*h)); dk.append((gp.trace_k-gm.trace_k)/(2*h))
 dgam=np.array(dgam); dK=np.array(dK); dk=np.array(dk)
 Ric=np.einsum('kkij->ij',dgam)-np.einsum('jkik->ij',dgam)+np.einsum('kkl,lij->ij',gam,gam)-np.einsum('kjl,lik->ij',gam,gam)
 R=np.einsum('ij,ij',inv,Ric); f=F();assert l.ps_evaluate_boosted(c.byref(tab),c.byref(p),v,D3(*x),c.byref(f))==0
 AA=np.array(f.a); EB=np.array(f.ebar); BB=np.array(f.bbar); pp=np.array(f.phibar); energy=sum(EB[i]@met@EB[i]+BB[i]@met@BB[i] for i in range(2))/g.sqrt_gamma**2+p.mu**2*(np.dot(pp,pp)/g.sqrt_gamma**2+sum(a@inv@a for a in AA))
 H=R+g.trace_k**2-np.einsum('ik,jl,ij,kl',inv,inv,K,K)-2*energy
 cov=np.einsum('jk,jki->i',inv,dK)-np.einsum('jk,ljk,li->i',inv,gam,K)-np.einsum('jk,lji,kl->i',inv,gam,K)-dk
 mom=inv@cov-2/g.sqrt_gamma*inv@(sum(np.cross(EB[i],BB[i])+p.mu**2*pp[i]*AA[i] for i in range(2)))
 return H,mom,g.trace_k
for x in [np.array([.5,.3,1.1]),np.array([1.4,.7,2.1])]:
 coarse, _, _ = calc(x,.04)
 fine, momentum, trace = calc(x,.01)
 print(f'{x}: H(.04)={coarse:.6g}, H(.01)={fine:.6g}, |M(.01)|={np.linalg.norm(momentum):.6g}, K={trace:.6g}')
 if abs(fine) >= abs(coarse) or abs(fine) > 5e-4 or np.linalg.norm(momentum) > 5e-4:
  raise AssertionError('Boosted seed constraints did not meet the test tolerance')
print('Boosted isolated-star constraint checks passed (limited sample).')
