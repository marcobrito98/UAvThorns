#!/usr/bin/env python3
"""Prepare, run, and plot the boosted notebook's single-grid convergence cases."""
import argparse
import json
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile

THORN = Path(__file__).resolve().parents[1]
NOTEBOOK = THORN / 'test/proca_boost_tests.ipynb'
CLUSTER_ROOT = Path('/projects/F202407872CPCAA2/marcobrito/ET_ID')
OUTPUTS = ['leanbssnmol-ham.xyz.asc', 'leanbssnmol-mom.xyz.asc',
           'uav_procastarpuncture-gauss1.xyz.asc', 'uav_procastarpuncture-gauss2.xyz.asc']

def cells():
    with NOTEBOOK.open() as f:
        return {c['id']: ''.join(c['source']) for c in json.load(f)['cells']}

def execute(source, context, name):
    exec(compile(source, name, 'exec'), context)

def prepared_directory(path):
    path = path.resolve()
    if (path / 'manifest.json').is_file():
        return path
    candidates = sorted(p for p in path.glob('proca_test_*/manifest.json') if p.is_file())
    if len(candidates) == 1:
        print('Using prepared directory:', candidates[0].parent, flush=True)
        return candidates[0].parent
    if not candidates:
        raise FileNotFoundError(f'No manifest.json in {path} or its proca_test_* subdirectories; run prepare first.')
    raise ValueError(f'Multiple prepared runs in {path}; specify one explicitly: ' + ', '.join(str(p.parent) for p in candidates))

def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest='command', required=True)
    a = sub.add_parser('prepare', help='create parameter files and run standalone checks')
    a.add_argument('--executable', type=Path, default=CLUSTER_ROOT/'Cactus/exe/cactus_ET', help='Cactus executable (cluster default: %(default)s)')
    a.add_argument('--star-data', type=Path, default=CLUSTER_ROOT/'par_files/initial_data_BS/0.82.dat', help='star table (cluster default: %(default)s)')
    a.add_argument('--work-root', type=Path, default=CLUSTER_ROOT/'Cactus/repos/UAvThorns/proca-tests', help='parent directory for prepared runs (cluster default: %(default)s)')
    a.add_argument('--spacings', nargs='+', type=float, default=[.25,.125,.0625])
    a.add_argument('--spectral', nargs=3, type=int, default=[48,48,32])
    a.add_argument('--spectral-high', nargs=3, type=int, help='optional distinct higher spectral resolution')
    a.add_argument('--no-spectral-test', action='store_true')
    a.add_argument('--velocity', nargs=3, type=float, default=[0,-.08,0])
    a.add_argument('--domain', type=float, default=4.)
    a.add_argument('--mask-box', type=float, default=2.5)
    a.add_argument('--mask-radius', type=float, default=1.5)
    a.add_argument('--puncture', nargs=3, type=float, default=[2.125,0,0])
    a.add_argument('--compiler', default='gcc')
    a = sub.add_parser('run', help='run one prepared case inside an allocation')
    a.add_argument('directory', type=Path); a.add_argument('case')
    a.add_argument('--launcher', default='', help='launcher prefix, e.g. "srun -n 16" or "mpirun -np 16"')
    a.add_argument('--threads', type=int, default=1)
    a = sub.add_parser('analyze', help='write RMS table and PNG/PDF plots')
    a.add_argument('directory', type=Path)
    args = p.parse_args(); code = cells()
    if args.command == 'prepare':
        if any(n <= 0 for n in args.spectral) or (args.spectral_high and any(n <= 0 for n in args.spectral_high)):
            p.error('spectral grid sizes must be positive')
        if args.spectral_high == args.spectral and not args.no_spectral_test:
            p.error('--spectral-high must differ from --spectral; otherwise it repeats the same case')
        # Configuration comes from the command line, not the user-editable
        # notebook cell (which may contain cluster-specific or invalid code).
        ctx = {'Path': Path, 'math': math, 'os': os, 're': re,
               'subprocess': subprocess, 'sys': sys, 'tempfile': tempfile}
        ctx.update(THORN=THORN, CACTUS_EXE=args.executable.resolve(), STAR_DATA=args.star_data.resolve(),
                   TEMPLATE=THORN/'par/proca_star_puncture.par', WORK_ROOT=args.work_root.resolve(),
                   SPACINGS=tuple(args.spacings), SPECTRAL_BASE=tuple(args.spectral),
                   SPECTRAL_HIGH=tuple(args.spectral_high or args.spectral),
                   RUN_SPECTRAL_TEST=args.spectral_high is not None and not args.no_spectral_test,
                   BOOST_VELOCITY=tuple(args.velocity), DOMAIN_HALF_WIDTH=args.domain,
                   MASK_BOX=args.mask_box, MASK_RADIUS=args.mask_radius, PUNCTURE_CENTER=tuple(args.puncture),
                   MPI_PROCESSES=1)
        execute(code['proca-02'], ctx, 'validation')
        for name in ('proca-04','proca-boost-test'):
            execute(code[name].replace('"gcc"', repr(args.compiler)), ctx, name)
        execute(code['proca-06'], ctx, 'prepare cases')
        run = ctx['RUN_DIR']
        # Carpet otherwise writes ghost points by default, which can count
        # overlapping MPI subdomains multiple times in the constraint norms.
        for case in ctx['cases']:
            with (run / (case[0] + '.par')).open('a') as par:
                par.write('\nIOASCII::output_ghost_points = no\n')
        manifest = {k: ctx[k] for k in ('cases','PUNCTURE_CENTER','MASK_RADIUS','MASK_BOX','RUN_SPECTRAL_TEST')}
        manifest.update(executable=str(ctx['CACTUS_EXE']), thorn=str(THORN), template=ctx['template'])
        (run/'manifest.json').write_text(json.dumps(manifest, indent=2)+'\n')
        print('\nPrepared directory:', run, '\nCases:', ', '.join(c[0] for c in ctx['cases']))
    elif args.command == 'run':
        run = prepared_directory(args.directory); manifest = json.loads((run/'manifest.json').read_text())
        if args.case not in [c[0] for c in manifest['cases']]: p.error('unknown case')
        if args.threads < 1: p.error('--threads must be positive')
        out = run/args.case; log = run/(args.case+'.log')
        if out.exists() or log.exists(): raise FileExistsError('Output or log already exists; choose a fresh prepared directory')
        env = dict(os.environ, OMP_NUM_THREADS=str(args.threads))
        command = shlex.split(args.launcher) + [manifest['executable'], str(run/(args.case+'.par'))]
        print('Running:', shlex.join(command), flush=True)
        with log.open('x') as stream:
            result = subprocess.run(command, cwd=run, env=env, stdout=stream, stderr=subprocess.STDOUT)
        if result.returncode: raise RuntimeError(f'Cactus exited {result.returncode}; inspect {log}')
        for filename in OUTPUTS:
            if not (out/filename).is_file(): raise FileNotFoundError(f'Missing {out/filename}; inspect {log}')
        print('Completed:', args.case)
    else:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        run = prepared_directory(args.directory); m = json.loads((run/'manifest.json').read_text())
        if Path(m['thorn']).resolve() != THORN: raise ValueError('Notebook thorn path differs from preparation; analyze on the same filesystem')
        ctx = {'RUN_DIR':run, 'THORN':THORN, 'PUNCTURE_CENTER':m['PUNCTURE_CENTER'],
               'MASK_RADIUS':m['MASK_RADIUS'], 'MASK_BOX':m['MASK_BOX'], 'cases':m['cases'],
               'RUN_SPECTRAL_TEST':m['RUN_SPECTRAL_TEST'], 'template':m['template'],
               'sys':sys, 'subprocess':subprocess, 'math':__import__('math'), 're':__import__('re'), 'plt':plt}
        for case in m['cases']:
            for filename in OUTPUTS:
                if not (run/case[0]/filename).is_file(): raise FileNotFoundError(f'Case {case[0]} incomplete: missing {filename}')
        execute(code['proca-10'], ctx, 'constraint analysis')
        (run/'results.json').write_text(json.dumps(ctx['results'], indent=2)+'\n')
        def save_plot(name, source):
            source = '\n'.join(line for line in source.splitlines() if not line.lstrip().startswith('%'))
            source = source.replace('plt.show()', f"fig.savefig(str(RUN_DIR / '{name}.png'), dpi=180); fig.savefig(str(RUN_DIR / '{name}.pdf')); plt.close(fig)")
            execute(source, ctx, name)
        save_plot('constraint_convergence', code['proca-12'])
        # The profile cell expects the notebook's template parameter reader.
        exec('def scalar_parameter(text, name, default=None):\n import re\n m=re.search(r"(?mi)^\\s*"+re.escape(name)+r"\\s*=\\s*([^#\\s]+)", text)\n return float(m.group(1).replace("D","e").replace("d","e")) if m else default', ctx)
        save_plot('hamiltonian_profiles', code['proca-profile-convergence'])
        print('Results and plots saved in', run)

if __name__ == '__main__': main()
