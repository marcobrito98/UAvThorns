"""Initial-slice round trip: target a puncture ADM mass, then replay its bare mass."""
import argparse
import os
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable', type=Path, required=True)
    parser.add_argument('--star-data', type=Path, required=True)
    args = parser.parse_args()
    exe = args.executable.resolve()
    template = (Path(__file__).resolve().parents[1] / 'par/proca_star_puncture_boost.par').read_text()
    for key, value in {
        'UAv_ProcaStarPuncture::star_file': '"' + str(args.star_data.resolve()) + '"',
        'Cactus::cctk_itlast': 0, 'TwoPunctures::Newton_tol': '1e-10',
        'TwoPunctures::npoints_A': 12, 'TwoPunctures::npoints_B': 12, 'TwoPunctures::npoints_phi': 8,
    }.items():
        template, count = re.subn('^' + re.escape(key) + r'\s*=.*$', lambda _: f'{key} = {value}',
                                  template, flags=re.M)
        if count != 1:
            raise ValueError(f'Expected one {key} assignment in the boost example')
    template += '\nIOASCII::out3D_every = 1\nIOASCII::out3D_vars = "ADMBase::metric ADMBase::curv"\n'
    work = Path(tempfile.mkdtemp(prefix='proca-target-mass-'))

    def run(name, par, expect_error=False):
        path = work / (name + '.par')
        path.write_text(par)
        log = work / (name + '.log')
        with log.open('w') as stream:
            proc = subprocess.run([str(exe), str(path)], cwd=work, stdout=stream, stderr=subprocess.STDOUT,
                                  env=dict(os.environ, OMP_NUM_THREADS='1'))
        if (proc.returncode != 0) != expect_error:
            raise RuntimeError(f'Unexpected Cactus exit code {proc.returncode}; see {log}')
        return log.read_text()

    target_options = '\nTwoPunctures::give_bare_mass = no\nTwoPunctures::target_M_plus = 0.6\n'
    bad = run('bad', template + target_options + 'TwoPunctures::target_M_minus = 0.1\n', True)
    assert 'target_M_minus = 0: the second focus' in bad
    log = run('target', template + target_options + 'TwoPunctures::target_M_minus = 0\n')
    bare, minus = re.search(r'The two puncture masses are mp=(\S+) and mm=(\S+)', log).groups()
    measured = float(re.search(r'Puncture 1 ADM mass is (\S+)', log)[1])
    assert abs(measured - .6) <= 1e-10 and float(minus) == 0
    replay = re.sub(r'^TwoPunctures::par_m_plus\s*=.*$', 'TwoPunctures::par_m_plus = ' + bare,
                    template, flags=re.M)
    log = run('bare', replay)
    assert abs(float(re.search(r'Puncture 1 ADM mass is (\S+)', log)[1]) - measured) < 1e-9
    for name in ('admbase-metric.xyz.asc', 'admbase-curv.xyz.asc'):
        target, fixed = (np.loadtxt(work / run_name / name) for run_name in ('target', 'bare'))
        np.testing.assert_array_equal(target[:, :12], fixed[:, :12])
        np.testing.assert_allclose(target[:, 12:], fixed[:, 12:], atol=1e-8, rtol=1e-8, equal_nan=False)
    print(f'Passed: bare={bare}, ADM={measured:.15g}, minus={minus}; logs in {work}')


if __name__ == '__main__':
    main()
