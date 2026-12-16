#!/usr/bin/env python3
"""Check the isolated-star Hamiltonian constraint by finite differences.

Usage: python3 test/star_geometry_constraint_test.py /path/to/0.82.dat
This is an independent diagnostic of the reconstructed seed geometry; it
is not a curved-background black-hole constraint solver.
"""
import ctypes as c
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np

D3 = c.c_double * 3
M3 = D3 * 3

class Table(c.Structure):
    _fields_ = [('nr', c.c_size_t), ('nt', c.c_size_t), ('dx', c.c_double),
                ('dt', c.c_double), ('values', c.POINTER(c.c_double))]

class Parameters(c.Structure):
    _fields_ = [('center', D3), ('axis', D3), ('compactification', c.c_double),
                ('mu', c.c_double), ('omega', c.c_double), ('field_scale', c.c_double)]

class Point(c.Structure):
    _fields_ = [('a', D3), ('ebar', D3), ('phibar', c.c_double), ('curl_a', D3),
                ('curl_a2', c.c_double), ('f1', c.c_double), ('f2', c.c_double), ('f0', c.c_double)]

class Geometry(c.Structure):
    _fields_ = [('metric', M3), ('inverse_metric', M3), ('sqrt_gamma', c.c_double),
                ('stationary_lapse', c.c_double)]

def main(path):
    thorn = Path(__file__).resolve().parents[1]
    with tempfile.TemporaryDirectory(prefix='star-geometry-') as tmp:
        libpath = Path(tmp) / 'star_data.so'
        subprocess.run(['gcc', '-std=c99', '-O2', '-shared', '-fPIC',
                        str(thorn/'src/star_data.c'), '-lm', '-o', str(libpath)], check=True)
        lib = c.CDLL(str(libpath)); table = Table(); error = c.create_string_buffer(256)
        lib.ps_load.argtypes = [c.POINTER(Table), c.c_char_p, c.c_char_p, c.c_size_t]
        if lib.ps_load(c.byref(table), str(path).encode(), error, len(error)):
            raise RuntimeError(error.value.decode())
        lib.ps_evaluate_star_geometry.argtypes = [c.POINTER(Table), c.POINTER(Parameters),
            c.POINTER(c.c_double), c.POINTER(Point), c.POINTER(Geometry)]
        lib.ps_free.argtypes = [c.POINTER(Table)]
        pars = Parameters(D3(0,0,0), D3(0,0,1), 1, 1.5702, 0.82, 1)

        def evaluate(x):
            point, geom = Point(), Geometry()
            if lib.ps_evaluate_star_geometry(c.byref(table), c.byref(pars), D3(*x),
                                             c.byref(point), c.byref(geom)):
                raise RuntimeError(f'Cannot evaluate geometry at {x}')
            return point, geom

        def christoffel(x, h):
            _, geom = evaluate(x)
            inv = np.array(geom.inverse_metric)
            dg = []
            for i in range(3):
                delta = np.zeros(3); delta[i] = h
                plus = np.array(evaluate(x+delta)[1].metric)
                minus = np.array(evaluate(x-delta)[1].metric)
                dg.append((plus-minus)/(2*h))
            dg = np.array(dg)  # dg[i,j,k] = partial_i gamma_jk
            terms = dg + dg.transpose(1,0,2) - dg.transpose(1,2,0)
            return np.einsum('kl,ijl->kij', inv, terms)/2

        def residual(x, h):
            point, geom = evaluate(x)
            g, inv = np.array(geom.metric), np.array(geom.inverse_metric)
            gamma = christoffel(x, h)
            derivatives = []
            for i in range(3):
                delta = np.zeros(3); delta[i] = h
                derivatives.append((christoffel(x+delta,h)-christoffel(x-delta,h))/(2*h))
            dg = np.array(derivatives)
            ricci = (np.einsum('kkij->ij', dg) - np.einsum('jkik->ij', dg)
                     + np.einsum('kkl,lij->ij', gamma, gamma)
                     - np.einsum('kjl,lik->ij', gamma, gamma))
            curvature = np.einsum('ij,ij', inv, ricci)
            electric = np.array(point.ebar)/geom.sqrt_gamma
            magnetic = np.array(point.curl_a)/geom.sqrt_gamma
            potential = np.array(point.a)
            phi = point.phibar/geom.sqrt_gamma
            # ComplexProcaEvolve normalization: 8*pi*rho is the bracket.
            energy8pi = (electric@g@electric + magnetic@g@magnetic
                         + pars.mu**2*(phi**2 + potential@inv@potential))
            return curvature - 2*energy8pi  # K_ij=0: R - 16*pi*rho

        try:
            for x in (np.array([.5,.3,1.1]), np.array([1.4,.7,2.1])):
                coarse, fine = residual(x,.04), residual(x,.01)
                print(f'{x}: H(h=.04)={coarse:.6g}, H(h=.01)={fine:.6g}')
                if abs(fine) > 5e-4 or abs(fine) >= abs(coarse):
                    raise AssertionError('The finite-difference Hamiltonian residual did not decrease as expected')
            print('Isolated-star Hamiltonian checks passed (limited sample).')
        finally:
            lib.ps_free(c.byref(table))

if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    main(Path(sys.argv[1]))
