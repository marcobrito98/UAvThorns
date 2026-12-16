#!/usr/bin/env python3
"""Measure axis/focus amplification when differentiating exact smooth data.

This uses TwoPunctures' actual Chebyshev/Fourier differentiation on sampled
analytic functions, followed by independent coordinate-transform formulas.
It does NOT solve the constraints and does NOT need the star table. The
collocation-point RMS is not a physical volume norm: the points cluster near
the coordinate singularities. Build the chosen Cactus configuration first.
"""
import argparse
import ctypes
from pathlib import Path
import subprocess
import tempfile

import numpy as np

THORN = Path(__file__).resolve().parents[1]
CACTUS = THORN.parents[2]


def build_bridge(root, configuration, target):
    bindings = root / 'configs' / configuration / 'bindings' / 'include'
    include = [bindings, bindings / 'TwoPunctures',
               root / 'configs' / configuration / 'config-data',
               root / 'repos' / 'flesh' / 'src' / 'include',
               root / 'repos' / 'UAvThorns' / 'TwoPunctures' / 'src']
    if not (bindings / 'TwoPunctures' / 'cctk.h').is_file():
        raise FileNotFoundError('Build this Cactus configuration with UAvThorns/TwoPunctures first')
    source = root / 'repos' / 'UAvThorns' / 'TwoPunctures' / 'src'
    command = ['gcc', '-DCCODE', '-O2', '-shared', '-fPIC', '-fvisibility=hidden',
               '-ffunction-sections', '-fdata-sections']
    command += ['-I' + str(p) for p in include]
    command += [str(THORN / 'test' / 'spectral_derivative_bridge.c'),
                str(source / 'FuncAndJacobian.c'), str(source / 'TP_utilities.c'),
                '-Wl,--gc-sections', '-Wl,-z,defs', '-lm', '-o', str(target)]
    subprocess.run(command, check=True)
    lib = ctypes.CDLL(str(target))
    pointer = ctypes.POINTER(ctypes.c_double)
    lib.spectral_test_derivatives.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int,
                                              pointer, pointer]
    return lib


def differentiate(lib, values):
    values = np.ascontiguousarray(values, dtype=np.float64)
    nphi, n2, n1 = values.shape
    result = np.empty((9,) + values.shape)
    pointer = ctypes.POINTER(ctypes.c_double)
    lib.spectral_test_derivatives(n1, n2, nphi, values.ctypes.data_as(pointer),
                                  result.ctypes.data_as(pointer))
    return result


def diagnose(lib, n, b):
    nphi = max(8, 2 * ((n + 2) // 3))
    A = -np.cos(np.pi * (np.arange(n) + .5) / n)
    B = -np.cos(np.pi * (np.arange(n) + .5) / n)
    phi = 2*np.pi*np.arange(nphi)/nphi
    pp, BB, AA = np.meshgrid(phi, B, A, indexing='ij')

    # First verify the bridge and ordering against an exactly representable
    # polynomial/Fourier mode, independently of the Cartesian conversion.
    probe = AA**2 + .25*BB**2 + .1*np.cos(pp)
    dp = differentiate(lib, probe)
    expected = (2*AA, .5*BB, -.1*np.sin(pp), 2+0*AA, .5+0*AA, -.1*np.cos(pp))
    error = max(float(np.max(np.abs(dp[i]-v))) for i,v in zip((0,1,2,3,6,8),expected))
    # Second Chebyshev derivatives amplify roundoff approximately as n^4.
    if error > 1e-12 + 1e-14*n**4:
        raise AssertionError('Spectral derivative bridge/order failed its analytic check: {}'.format(error))

    X = 2*np.arctanh((AA+1)/2)
    R = np.pi/2 + 2*np.arctan(BB)
    x = b*np.cosh(X)*np.cos(R)
    rho = b*np.sinh(X)*np.sin(R)
    y, z = rho*np.cos(pp), rho*np.sin(pp)
    a = b*np.sinh(X)*np.cos(R)
    c = b*np.cosh(X)*np.sin(R)
    h2 = a*a+c*c
    region = x*x+y*y+z*z < 25
    masks = {'local': region, 'away from axis': region & (rho > .1)}

    results = {}
    for label, center, width in [('vector profile', (-1.5,.3,-.2), .3),
                                 ('scalar profile', (-1.3,.2,-.1), .2)]:
        delta = np.stack((x-center[0], y-center[1], z-center[2]), axis=-1)
        r2 = np.sum(delta*delta, axis=-1)
        value = np.exp(-width*r2)  # Unit amplitude makes the error scale clear.
        exact_grad = -2*width*delta*value[...,None]
        exact_lap = (4*width*width*r2-6*width)*value
        v = value/(AA-1)          # TwoPunctures represents the physical field as (A-1)*v.
        d = differentiate(lib, v)
        AX = 1-((AA+1)/2)**2
        BR = (1+BB*BB)/2
        UX = AX*(v+(AA-1)*d[0])
        UR = BR*(AA-1)*d[1]
        Uphi = (AA-1)*d[2]
        UXX = AX*AX*(2*d[0]+(AA-1)*d[3])-((AA+1)/2)*AX*(v+(AA-1)*d[0])
        URR = BR*BR*(AA-1)*d[6]+BB*BR*(AA-1)*d[1]
        Ux = (a*UX-c*UR)/h2
        Ur = (c*UX+a*UR)/h2
        Uy = Ur*np.cos(pp)-Uphi/rho*np.sin(pp)
        Uz = Ur*np.sin(pp)+Uphi/rho*np.cos(pp)
        lap = (UXX+URR+UX/np.tanh(X)+UR/np.tan(R))/h2 + (AA-1)*d[8]/rho**2
        grad_error = np.sqrt((Ux-exact_grad[...,0])**2+(Uy-exact_grad[...,1])**2
                             +(Uz-exact_grad[...,2])**2)
        lap_error = lap-exact_lap
        results[label] = {}
        for region_name,mask in masks.items():
            if not np.any(mask): raise ValueError('Empty analysis mask')
            grad_rms = float(np.sqrt(np.mean(grad_error[mask]**2)))
            lap_rms = float(np.sqrt(np.mean(lap_error[mask]**2)))
            results[label][region_name] = (grad_rms,lap_rms)
            print('{:2d}x{:2d}x{:2d}  {:14s}  {:14s}  grad RMS={:.3e}  lap RMS={:.3e}  points={}'.format(
                  n,n,nphi,label,region_name,grad_rms,lap_rms,np.count_nonzero(mask)), flush=True)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cactus-root',type=Path,default=CACTUS)
    parser.add_argument('--configuration',default='ET')
    parser.add_argument('--resolutions',type=int,nargs='+',default=[12,24,48])
    args = parser.parse_args()
    if len(args.resolutions)<2 or any(n<8 for n in args.resolutions) or any(a>=b for a,b in zip(args.resolutions,args.resolutions[1:])):
        parser.error('provide at least two strictly increasing resolutions >= 8')
    print('Exact unit-amplitude Gaussian samples; RMS is over collocation points, not coordinate volume.')
    with tempfile.TemporaryDirectory(prefix='spectral-axis-diagnostic-') as tmp:
        lib = build_bridge(args.cactus_root.resolve(),args.configuration,Path(tmp)/'bridge.so')
        results = [diagnose(lib,n,2.) for n in args.resolutions]
    for label in ('vector profile','scalar profile'):
        first = results[0][label]['away from axis']
        last = results[-1][label]['away from axis']
        if not (last[0] < first[0] and last[1] < first[1]):
            raise AssertionError('{}: away-axis error did not improve'.format(label))
    print('Away-axis analytic errors decreased. The local RMS exposes singular-coordinate amplification;')
    print('this diagnostic does not establish convergence of physical initial data.')


if __name__ == '__main__':
    main()
